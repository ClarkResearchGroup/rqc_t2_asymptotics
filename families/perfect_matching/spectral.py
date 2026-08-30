#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The subdominant modulus WITHOUT `dgeev`: one layer is reversible on each closed
class, so the gap is a SYMMETRIC eigenproblem and ARPACK reaches it.

**THIS FILE IS FAMILY-INDEPENDENT AND IS MARKED FOR PROMOTION TO
`shared/notions.py`, ALONGSIDE (NOT REPLACING) `subdominant_modulus`.**  It
lives here only because `shared/` is not the Implementer's to write, which is
the same reason `dense.py` and `deviation.py` sit here; promoting it should be
a move, not a rewrite.  Nothing below mentions perfect matchings.  The two
inputs it needs are shared facts, not family facts: `A7`'s two closed classes
per sector, and `A6`'s reversibility of ONE layer, which holds for every
architecture in the grid (for a *product* of layers only when the layer word is
a palindrome -- see the availability note below).  Speed-audit finding SF3.

WHY.  `np.linalg.eigvals` computes the entire nonsymmetric spectrum of a
`2^n x 2^n` matrix to return one number: measured 26.9 s (same) / 35.4 s
(mixed) at `n = 12`, and `N -> 4N` per size makes that `~1700-2200 s` at
`n = 14` -- on its own 15-18x the 120 s cap, and (SF7) a single LAPACK call, so
`budget.hard_cap` would not stop it until it finished.  Restricting to a closed
class, gauging to the reversible form and asking ARPACK for the top few modes
is 149-186x faster at `n = 12` and puts `n = 14` inside the cap.

WHAT IT RETURNS, AND WHAT THAT NAME PROMISES.  `subdominant_modulus_reversible`
returns the largest `|eigenvalue|` strictly below 1, GIVEN that the supplied
class decomposition is closed and that the layer is reversible on each class.
Both halves of that "given" are ASSERTED here rather than assumed, and they
have to be, because each is blind to a corruption the other catches (see
`assert_gauge_self_adjoint` and the unit-mode count in `_class_spectrum`).
That is the naming rule this repo already applies to its oracles: a check
named for a sufficient condition whose body tests a necessary one is how a gate
stops being a gate.

THE CONDITIONING QUESTION, answered rather than waved at.  The correctness
audit's Class 2 says a symmetrised gauge returns plausible noise in the tails
past a measured size ceiling, and this route symmetrises.  It does not bite
here, for two independent reasons, and both are recorded so nobody re-opens it:

  (a) `kappa(D^{1/2}) = sqrt(pi_max/pi_min)` on the LABEL measure is `8.1e1 /
      2.4e2 / 7.3e2` at `n = 8 / 10 / 12` and `~2.2e3` at `n = 14`.  It grows
      like `3^(n/2)`.  That is nothing like the `e^Theta(N)` of the lumped
      shell chain, which is the object the `N ~ 200` ceiling was measured on.
      The two are different measures and the ceiling does not transfer.
  (b) Class 2's failure is in the EIGENVECTOR route, not in the gauge.  This
      function returns a MODULUS, not a mode, by the same explicit design
      decision as `shared.notions.subdominant_modulus`.

WHY THE GAUGE IS BUILT FROM `pi` AND NOT FROM `sqrt(K_ij K_ji)`.  `PATTERN.md`
section 2.5 prefers the geometric-mean form, because it never mentions `pi` and
cannot overflow.  It is deliberately NOT used here, and the reason is the
guard: `sqrt(K_ij K_ji)` is symmetric BY CONSTRUCTION, so
`assert_gauge_self_adjoint` run against it is an identity and can never fail --
the exact "guard incapable of failing because both its clauses are identities
on the route that calls it" defect `CONVENTIONS.md` records.  The overflow
argument that motivates the geometric mean does not apply at `kappa ~ 2e3`, so
here the live guard is worth more than the better conditioning.  A family whose
label measure has a large dynamic range should revisit that trade and will need
a different guard.

AVAILABILITY.  One layer of every architecture in the grid is reversible
(`A6`).  A PRODUCT of layers is reversible only when the layer word is a
palindrome, so for `brickwork/*` at even depth this route is unavailable --
but the spectral gap is a property of ONE PERIOD, and a period there is two
layers whose word is `AB`, not a palindrome.  Check `A6` for the period you are
handing in, not for a single layer, before using this on an alternating family.
"""

import numpy as np
import scipy.sparse.linalg as SLA

from shared import kernels as K_

#: A returned eigenvalue this close to 1 in modulus counts as stationary.
#: Same value and same role as `shared.notions.STATIONARY_TOL`.
STATIONARY_TOL = 1e-8

#: How many modes ARPACK is asked for.  `k` bounds the unit-mode guard: with
#: `eigsh(k)` the count can only see up to `k` near-unit modes, so F14's check
#: weakens from exact to "detects up to `k-1` spurious unit modes per class".
#: The failure it exists to catch is a frozen site, which multiplies the unit
#: eigenspace by `2^(#frozen)`, so `k = 8` keeps it comfortably above the
#: smallest instance of that bug.
DEFAULT_K = 8

#: Below this class size the dense symmetric solve is faster than ARPACK and
#: has no convergence mode at all, so it is used instead.  Not a tolerance.
DENSE_BELOW = 128


def closed_classes(n, q, sector):
    """ `A7`'s ergodic decomposition, as `(name, indices, pi_on_indices)`.

    Exactly two closed classes per sector, and **they are different objects in
    the two sectors** -- the single most-repeated error in this project is
    using the right property with the wrong witness, so the decomposition is
    returned as data rather than reconstructed at each call site:

        same    the two PARITY BLOCKS of the Hamming weight of `a`.  Both are
                non-trivial and both carry a stationary measure.
        mixed   the ABSORBING all-ones label (the identity Pauli, which the
                global twirl fixes) and ITS COMPLEMENT.  The first is a 1x1
                class with eigenvalue 1 and no subdominant mode; only the
                second contributes a decay rate.

    Trivial (size-1) classes are returned too, flagged, because dropping them
    silently is how a decomposition stops covering the space -- the caller
    asserts the cover.
    """
    N = 1 << n
    if sector == 'same':
        w = np.bitwise_count(np.arange(N, dtype=np.int64)) & 1
        return [(f'parity{p}', np.flatnonzero(w == p),
                 K_.stationary(n, q, 'same', p)) for p in (0, 1)]
    if sector == 'mixed':
        pi = K_.stationary(n, q, 'mixed')
        return [('non_identity', np.arange(N - 1), pi),
                ('identity_pauli', np.array([N - 1]), None)]
    raise ValueError(sector)


def assert_classes_cover(classes, n):
    """ `sum_C |C| == 2^n` and the classes are disjoint.

    The Class-1 companion check, in its non-lumped form: a dropped or
    double-counted class is a different bug from a wrong measure and this is
    the only thing that sees it.  Free.
    """
    idx = np.concatenate([c[1] for c in classes])
    if idx.size != (1 << n) or np.unique(idx).size != idx.size:
        raise AssertionError(
            f'the class decomposition does not partition the {1 << n} labels: '
            f'{idx.size} indices, {np.unique(idx).size} distinct. Anything '
            f'computed per class and maximised over classes would then be a '
            f'max over a subset, which is not a supremum.')


def _gauge(K, idx, pi):
    """ `S x = D^{1/2} K_C D^{-1/2} x` as a matrix-free operator on class `C`.

    `K_C` is `K[idx][:, idx]` and is never materialised: the class is closed,
    so scattering `x` into a full-length vector, applying `K`, and gathering
    the class entries back is the same operator on `4^n` bytes we already hold.
    Extracting the submatrix instead would cost an extra copy of up to `4^n`
    bytes, which at `n = 14` is 2 GiB the machine does not have (SF5).
    """
    s = np.sqrt(np.asarray(pi, float)[idx])
    if not np.all(s > 0):
        raise AssertionError(
            'the stationary measure vanishes somewhere on its own class. That '
            'means the measure and the class do not match -- the commonest '
            'form is a same-sign parity block gauged by the other parity\'s '
            'measure, or by the mixed sector\'s.')
    N = K.shape[0]
    buf = np.zeros(N)

    def mv(x):
        buf[:] = 0.0
        buf[idx] = np.asarray(x, float).ravel()/s
        return s*(K @ buf)[idx]

    return SLA.LinearOperator((idx.size, idx.size), matvec=mv, dtype=float), s


def assert_gauge_self_adjoint(op, tol=1e-10, probes=3, seed=0):
    """ `<S x, y> == <x, S y>`, by random bilinear probes.

    THE FIRST OF TWO GUARDS, AND IT IS BLIND TO WHAT THE SECOND CATCHES.
    Measured on deliberate corruptions (`all_notions.stage_gap_teeth`):

        gauge applied to the wrong index      residual 1.1e+00   CAUGHT
        the other sector's measure            residual 1.1e+00   CAUGHT
        two closed classes merged into one    residual 3.5e-16   MISSED

    The third is caught only by the unit-mode count, and the second moves the
    answer by `1e-6` -- a *plausible* wrong number, which is the failure class
    this project keeps meeting.  Report both; neither ranks above the other.

    A bilinear probe rather than an entrywise residual because the entrywise
    form needs `S` and `S^T` materialised, i.e. two more `4^n`-byte arrays.
    Random probes miss a non-self-adjoint operator only on a measure-zero set,
    and `probes=3` with a fixed seed makes the check reproducible.
    """
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(probes):
        x = rng.standard_normal(op.shape[0])
        y = rng.standard_normal(op.shape[0])
        lhs = float(np.dot(op.matvec(x), y))
        rhs = float(np.dot(x, op.matvec(y)))
        scale = max(abs(lhs), abs(rhs), 1.0)
        worst = max(worst, abs(lhs - rhs)/scale)
    if worst > tol:
        raise AssertionError(
            f'the gauged operator is not self-adjoint: relative residual '
            f'{worst:.3e} > {tol:.1e}. Either the class is not closed, or the '
            f'measure supplied is not the stationary measure OF THAT CLASS. '
            f'Both produce a plausible number: the wrong-measure case moved '
            f'the reported gap by 1e-6 in the measured instance.')
    return worst


def _class_spectrum(K, idx, pi, k, tol, unit_modes_expected=1):
    """ The top `k` eigenvalues of `K` restricted to one closed class, plus the
    self-adjointness residual and the unit-mode count. """
    op, s = _gauge(K, idx, pi)
    resid = assert_gauge_self_adjoint(op)
    m = idx.size
    if m <= DENSE_BELOW:
        S = np.empty((m, m))
        e = np.zeros(m)
        for j in range(m):
            e[:] = 0.0
            e[j] = 1.0
            S[:, j] = op.matvec(e)
        ev = np.linalg.eigvalsh(S)
        route = 'eigvalsh'
    else:
        kk = min(k, m - 2)
        ev = SLA.eigsh(op, k=kk, which='LM', return_eigenvectors=False,
                       tol=0.0)
        route = f'eigsh(k={kk})'
    ev = np.sort(np.asarray(ev, float))[::-1]

    near = ev[np.abs(np.abs(ev) - 1.0) <= tol]
    if near.size != unit_modes_expected:
        raise AssertionError(
            f'{near.size} eigenvalues of modulus 1 on this class, not the '
            f'{unit_modes_expected} a closed class has. THE OTHER GUARD IS '
            f'BLIND TO THIS: merging two closed classes leaves the gauged '
            f'operator perfectly self-adjoint (residual 3.5e-16 measured) and '
            f'produces exactly this count. The other direction -- more unit '
            f'modes than expected -- is a layer that does not cover every '
            f'site, which multiplies the unit eigenspace and would make this '
            f'function report ~1e-16, i.e. "converges in one layer", for a '
            f'chain that never converges.')
    if near.size and near.min() < 0:
        raise AssertionError(
            f'a modulus-1 eigenvalue is {near.min()!r}, not +1. The drop below '
            f'is by MODULUS, so a periodic chain\'s -1 would be discarded as '
            f'stationary and this function would report a decay rate for a '
            f'chain that oscillates forever.')
    below = np.abs(ev)[np.abs(ev) < 1 - tol]
    if below.size == 0:
        raise ValueError(
            f'every one of the {ev.size} eigenvalues returned for this class '
            f'is within {tol} of modulus 1; there is no decay mode to report. '
            f'If the route was ARPACK, raise k -- the top-k window may be all '
            f'stationary modes rather than the class having none.')
    return float(below.max()), resid, int(near.size), route


def subdominant_modulus_reversible(K, n, q, sector, k=DEFAULT_K,
                                   tol=STATIONARY_TOL, detail=False):
    """ The largest `|eigenvalue|` of `K` strictly below 1, via the reversible
    gauge on each closed class.

    Same quantity as `shared.notions.subdominant_modulus(K)` -- the max over
    BOTH ergodic classes, not `lambda_1` within the class of any one starting
    label -- and gated against it on the overlap `n <= 12` by
    `all_notions.stage_gap_gate`.  Do not substitute either for the
    within-class quantity that `eq:gaptotvd` bounds a TVD by (audit F5).

    `detail=True` additionally returns the per-class record: the class name,
    its subdominant modulus, the self-adjointness residual, the unit-mode
    count and which eigensolver ran.  That record is the evidence for the two
    guards, so a caller writing a reference value should keep it.
    """
    K = np.asarray(K, float)
    classes = closed_classes(n, q, sector)
    assert_classes_cover(classes, n)
    out, best = [], None
    for name, idx, pi in classes:
        if idx.size == 1:                       # absorbing: eigenvalue 1, no
            out.append(dict(cls=name, size=1, lam=None, resid=0.0,
                            unit_modes=1, route='trivial'))
            continue                            # decay mode to report
        lam, resid, nunit, route = _class_spectrum(K, idx, pi, k, tol)
        out.append(dict(cls=name, size=int(idx.size), lam=lam, resid=resid,
                        unit_modes=nunit, route=route))
        best = lam if best is None else max(best, lam)
    if best is None:
        raise ValueError('every closed class is trivial; there is no decay '
                         'mode to report')
    return (best, out) if detail else best
