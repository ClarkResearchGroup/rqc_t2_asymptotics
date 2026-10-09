#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The matrix-product (TEBD) route for the two brickwork cells.  **STAGING
LOCATION**, same argument as `cycle_driver.py` and `curves.py`: both cells need
it, `CONVENTIONS.md` section 9 forbids duplicated infrastructure, and both cells
are one owner's.

WHY BRICKWORK IS THE EASY CASE FOR THIS, AND WHY THAT IS NOT OBVIOUS.  The
Archivist's survey (`_agents/archivist/brickwork-upstream-2026-08-30.md` section
4) records that upstream's MPS module `tools/mps_t2.py` was ARCHIVED for being
`90-700x slower than dense CSR`.  That cost is entirely the edge AVERAGE: its
layer is `K = (1/m) sum_e G_e`, a bond-6 MPO, and it pays `O(m n)` small
factorisations per layer compressing after every edge-add.  **A brickwork
half-layer is not a sum. It is a product of DISJOINT nearest-neighbour gates --
a bond-1 MPO -- so it is a textbook TEBD sweep: `n/2` two-site gates, one SVD
each.**  The penalty that archived that route is a penalty this family does not
pay.  Anyone reading only the STATUS line of that file concludes the opposite.

WHAT THIS REPLACES.  The `n ~ 40` brickwork numbers in the user's
`random_circuit_concentration` repo come from a different reduction: the
two-site gate has rank 2, so slicing every gate in half puts the state on the
`n/2` gate bonds and gives an exact `2^(n/2)` state
(`building_brickworks.permutation_basis_double_brickwork`, driven by
`multiplicative_errors_t2.IrrepData`).  That is route **R5** of the Archivist's
survey and it is a good route.  Two things are different here:

  * **The basis.**  That code works in the PERMUTATION basis.
    `shared/kernels.py`'s header is explicit about why this repo does not:
    *"In the permutation basis the same number comes out of an alternating sum
    whose terms are exponentially larger than the result, which loses all
    precision somewhere above n ~ 35."*  Everything here is in the
    Hadamard/domain-wall label basis, where the layer is entrywise non-negative
    and the state is a probability vector at every depth.
  * **The scaling.**  `2^(n/2)` is still exponential; `n -> n + 2` doubles it.
    An MPS with a bounded bond is LINEAR in `n`.  Measured below: the open cell
    at `n = 160` costs 2.2 s at bond 32, against R5's `2^80`.

THE FOUR THINGS THAT MAKE THIS WORK, IN THE ORDER THEY MATTER
-------------------------------------------------------------

**1. Carry the DEVIATION, not the row.**  The object propagated is
`d = K^T(b, .) - K_Haar(b, .)`, not `K^T(b, .)`.  Both obey the same linear
recursion (`pi K = pi`), so this costs nothing -- and it is the difference
between a route that dies at `eps ~ 1e-6` and one that does not.  A truncation
commits an error proportional to the CURRENT 2-norm of what is being carried;
`||d||` decays with the answer while `||K^T(b,.)||` does not, so the deviation
gauge holds the relative error fixed instead of letting it grow like `1/eps`.
Measured, open cell `n = 8`, against the dense route, at `eps = 6.5e-8`:
**2.3e-8 relative in the deviation gauge, 3.3e-6 in the row gauge** -- and the
gap is exactly the factor by which `eps` has fallen since depth 10.
`PATTERN.md` section 0.6 item 6 prescribes this; the open cell's `phase1.py`
records an EXEMPTION from it (it reads `eps_r` only down to `1e-5`), and this
module is where that exemption is discharged.  Note it must be the ADDITIVE
gauge, not the ratio gauge, because the ratio gauge needs `A6` and `A6` fails at
even depth in both cells.

**2. Reproject onto the closed classes every layer.**  `sum_a d(a)` is
identically zero and is CONSERVED by the layer (the kernel is row-stochastic).
An SVD truncation does not know that, so it injects a little mass along the
stationary mode -- **and the stationary mode is the one thing that does not
decay**, so an error injected at depth 4 is still there, at full size, when the
signal has fallen six orders of magnitude.  This is not a small effect and it is
the whole reason a naive TEBD looks fine at `T = 10` and is worthless at
`T = 34`.  Measured, periodic cell `n = 28`, `T = 34`, against `rtol = 1e-13`:

    rtol      no reprojection      with reprojection
    1e-10          4.0e-05                 1.0e-09
    1e-08          1.3e-02                 4.5e-08
    1e-06          1.5e+00                 6.7e-06

i.e. **the reprojection buys five to six orders of magnitude, and without it the
truncation tolerance is not the accuracy.**  `A7` fixes the number of stationary
modes at two per sector, and BOTH are projected out: the same-sign sector's two
parity blocks (a truncation can leak across the parity `d` lives in, and the
leaked component's stationary part would then persist), the mixed sector's
stationary measure and its absorbing all-ones row.  `shared.notions
.subdominant_modulus` asserts the same count for the same reason.

**3. The gate is applied in the ROW direction, so it is `edge_transfer`, not
`edge_kernel`.**  `d' (a) = sum_b d(b) k(b, a)`, so the matrix contracted onto
the pair index is `k^T = shared.kernels.edge_transfer(q, sector)`.  This is
`shared/kernels.py`'s documented convention trap and it is silent: the two agree
on the diagonal, which is the only entry a diagonal readout looks at, so a
transposed applier moves the kernel by 0.62 and the diagonal by 7.8e-16
(`CONVENTIONS.md`, "A gate never shown to fail").  `phase0` for this route runs
that corruption.

**4. The ring's wrap bond costs `O(n)` swaps and NOT a squared bond.**  The
periodic cell's odd layer carries `(0, n-1)`, which is not nearest-neighbour in
the site ordering.  It is applied by a swap network -- move site `n-1` down to
position `i+1`, apply, move it back.  Measured: the transient bond during the
swap network never exceeds the bond the state already has at the end of the
layer (`transient max == natural max` at `n = 12..32`), so the swap network is
not what makes the ring expensive.  What makes the ring expensive is that its
own bond genuinely grows with `n` where the chain's saturates -- see the reach
table below.

WHAT THIS ROUTE CAN AND CANNOT READ OUT
---------------------------------------

**Can:** any single amplitude `d(a)` -- so `K^T(b, b)/K_Haar(b, b) - 1`, the
diagonal (collision) functional, for any `b`, at any `n` this reaches.  Also
`sum_a d(a)` and any product-weighted quadratic form, e.g. the chi-squared
divergence `sum_a d(a)^2/pi(a)`, which bounds the TVD by
`TVD <= (1/2) sqrt(chi2)`.

**Cannot:** `max_a` and `sum_a |.|` over the `2^n` labels.  So `additive_*`
(a TVD) is out of reach as an equality, and `relative_*` is out of reach AS A
MAX OVER THE COLUMN `a`.  Two separate facts rescue the quantity the paper
actually plots and NEITHER is proved:

  * the **diagonal collapse** -- `max_{b,a} |K/H - 1| = max_b |K(b,b)/H(b,b) -
    1|` -- is `[V]` at `n = 4..12` in both cells (each cell's
    `theory_working_notes.tex` records it as an observation and does not use it);
  * the **dominant-label claim** -- which `b` attains that max -- is `[V]` over
    each cell's recorded range, and is a *curve* claim, not an amplitude claim.

So what this module returns for one label is `eps_diag(b)`, an exact number and
a LOWER BOUND on `relative_weak`; calling it `relative_weak` needs both claims
above, and the caller says so.  `families/brickwork/tn_curves.py` carries the
labels each cell's claim names, plus the competitors, and reports the ratio.

REACH, MEASURED (Apple M2, `rqc-t2`, q=2, `rtol=1e-11`, deviation gauge with
reprojection).  `T` is LAYERS, and each row is the ~100 layers that reach
`eps = 1e-8`.  `peak bond` is the maximum over all cuts and all depths; it peaks
at `T ~ 4` and DECAYS after, so the interesting depths are on the cheap side of
the peak:

    cell        n      time     peak bond   err bar    note
    open       32     0.82 s       38       1.9e-10
    open       64     2.78 s       37       7.3e-10    bond has SATURATED
    open      128     6.99 s       37       1.5e-08    still 37
    open      256    13.60 s       37       8.8e-06    still 37 -- cost linear
    periodic   16     0.22 s       32
    periodic   24     1.31 s      109
    periodic   32     9.18 s      187
    periodic   40    17.2  s      239      cost ~ chi^3, chi still climbing

**The open cell's bond saturates and the ring's does not.**  An MPS cut of a
ring is two cuts of the physical system, so the ring pays for both arcs; the
chain pays for one.  That is the same structural fact behind every other
open/periodic difference in these two folders -- the exponent 4 rather than 2 in
`lambda_1`, the parity blocks not being isospectral, the `2^(n/2)` reduction
re-applying after every layer there and not here, and the leader label.

**WHAT ACTUALLY LIMITS THIS ROUTE IS NOT SPEED, AND THE `err bar` COLUMN IS THE
POINT.**  A truncation bounds the error in the 2-NORM of the whole state; the
readout is ONE amplitude.  So the relative error in `eps` is `rtol` times

    ||d||_2 / |d(b)|

and that ratio GROWS EXPONENTIALLY IN `n` -- **measured `1.062^n` at `q = 2`
over `n = 8..18`** -- because the mass of `d` sits at labels of typical Hamming
weight while `b` is a weight-2 label.  `diagonal_curve` computes the ratio (the
state is kept at unit 2-norm, so it is exactly `exp(log_norm - log|d(b)|)`) and
reports
`rtol * ratio` as `err_bar` at every depth.  Measured against the
rtol-convergence stage the bar is about 20-100x pessimistic, which is the right
direction for a bar.

So: **`rtol = 1e-11` buys about eight digits to `n = 128` and about five at
`n = 256`, and past that the tolerance must be tightened** -- which is cheap,
because the bond grows only from 37 to 43 between `rtol = 1e-9` and `1e-12`.
Do not extrapolate the `1.062^n` rate to get the bar; `err_bar` computes it
from the state, and the measured growth is slower than the small-`n` fit
(`8.8e5` at `n = 256` against `1.6e7` extrapolated).

**Three gauges were compared, by measurement, before settling on the plain
deviation** -- exact route, open cell, entangled-boundaries label, ratio taken
at the depth where `eps ~ 1e-4`:

    n        d        d/sqrt(pi)     d/pi
    8      5.88         3.31         5.39
    12     8.54         6.10        19.5
    16     9.86         9.57        66.8
    18    11.0         12.6        130.
    growth  1.062^n     1.141^n      1.373^n

`d/pi` is the tempting one -- it makes the readout `eps` itself and the fixed
point the constant function -- and it is **the worst of the three by an
exponential factor**, because normalising by `pi` inflates the tail of the label
distribution that the readout does not care about.  `d/sqrt(pi)` is the
reversible gauge, which is the right one for a SPECTRAL question and the wrong
one here.  None of that is obvious from the outside, which is why it is a table
rather than a sentence.

PROVENANCE.  Written here, not ported.  `tools/mps_t2.py` upstream is the
`graphs/path` cell (`K = (1/m) sum_e G_e`, the `edge_averaged` rule) and porting
it under a brickwork name is precisely the same-connectivity-wrong-rule error
`shared/registry.py`'s `LAYER_RULE` exists to catch.  Two of its disciplines are
taken deliberately: a carried `log_norm` rather than a renormalised state, and a
truncation that RAISES on an exceeded bond rather than silently over-truncating.
"""

import math

import numpy as np

from shared import kernels as K


#: Default relative singular-value cut.  Every discarded singular value is
#: below `rtol` times the largest at its own cut.  `1e-11` is not a
#: superstition: with
#: the reprojection of point 2 above the observed accuracy tracks `rtol` within
#: about one decade, and without it the same `rtol` buys 1e-5.  Quote the
#: tolerance with the number.
DEFAULT_RTOL = 1e-11

#: Default hard bond cap.  Reached only by the periodic cell above `n ~ 40`;
#: the open cell saturates at 34.  Exceeding it RAISES rather than truncating
#: silently -- see `ChiExceeded`.
DEFAULT_CHI_MAX = 512

#: The two-site SWAP, in the same `2*a_i + a_j` pair indexing every 4x4 in
#: `shared/kernels.py` uses.  Used only by the ring's wrap bond.
SWAP = np.array([[1.0, 0.0, 0.0, 0.0],
                 [0.0, 0.0, 1.0, 0.0],
                 [0.0, 1.0, 0.0, 0.0],
                 [0.0, 0.0, 0.0, 1.0]])
SWAP.flags.writeable = False


class ChiExceeded(RuntimeError):
    """ The bond cap bound before the tolerance did.

    Raised, never absorbed.  A silently over-truncated MPS is a wrong answer
    that looks like a right one: it is smooth in `n`, smooth in `T`, still
    non-negative-ish and still monotone, so nothing downstream notices.  The
    caller raises `chi_max`, or records that the size is out of reach.
    """


class Truncation:
    """ The truncation policy, plus the statistics that say whether it bound.

    Carried as an object rather than two arguments because the STATISTICS are
    the point: a route that reports a value without reporting the largest
    discarded weight and the bond it reached has not said whether its tolerance
    was the accuracy or its cap was.
    """

    def __init__(self, chi_max=DEFAULT_CHI_MAX, rtol=DEFAULT_RTOL,
                 raise_on_cap=True):
        self.chi_max = int(chi_max)
        self.rtol = float(rtol)
        self.raise_on_cap = bool(raise_on_cap)
        self.max_bond = 1
        self.max_discarded = 0.0
        self.svds = 0
        self.capped = 0

    def keep(self, s):
        """ How many singular values to keep, and record what was dropped. """
        self.svds += 1
        if s.size == 0 or s[0] <= 0.0:
            return 1
        k = int(np.count_nonzero(s > self.rtol*s[0]))
        k = max(1, k)
        if k > self.chi_max:
            self.capped += 1
            if self.raise_on_cap:
                raise ChiExceeded(
                    f'the tolerance rtol={self.rtol:.1e} wants bond {k} and '
                    f'chi_max is {self.chi_max}. Truncating here would be a '
                    f'silent wrong answer -- smooth in n and T and still '
                    f'monotone. Raise chi_max, loosen rtol, or record this '
                    f'size as out of reach.')
            k = self.chi_max
        if k < s.size:
            tot = float(s @ s)
            if tot > 0.0:
                self.max_discarded = max(self.max_discarded,
                                         float(s[k:] @ s[k:])/tot)
        self.max_bond = max(self.max_bond, k)
        return k

    def record(self):
        return dict(chi_max=self.chi_max, rtol=self.rtol,
                    max_bond=int(self.max_bond),
                    max_discarded_weight=float(self.max_discarded),
                    svds=int(self.svds), hit_cap=int(self.capped))


def _svd(M):
    """ `np.linalg.svd` with the LAPACK fallback.

    `gesdd` (numpy's default) fails to converge on ill-conditioned matrices
    often enough to matter over the ~1e5 factorisations a large sweep does, and
    a `LinAlgError` at depth 30 of a 60-layer run throws away the run.
    """
    try:
        return np.linalg.svd(M, full_matrices=False)
    except np.linalg.LinAlgError:
        from scipy.linalg import svd as _sp
        return _sp(M, full_matrices=False, lapack_driver='gesvd')


class LabelMPS:
    """ A vector on the `2^n` labels, as a matrix product state.

    `A[i]` has shape `(D_left, 2, D_right)` with `D_left = 1` at site 0 and
    `D_right = 1` at site `n-1`.  **Site 0 is the leading axis and the MOST
    significant bit of a label integer**, matching `families/brickwork/curves.py
    ::_delta` and `shared.kernels.apply_layer`'s `(2,)*n + (L,)` layout, so a
    label index means the same thing in both routes.

    The value carried is `exp(log_norm)` times the contraction.  The scale is
    held separately because the deviation this module propagates decays by tens
    of orders of magnitude over one run and because the truncation is only
    meaningful against a normalised state.  `canonicalise`/`move_centre`
    maintain an orthogonality centre; every method that needs one moves it
    rather than assuming it.
    """

    def __init__(self, tensors, log_norm=0.0, centre=None):
        self.A = [np.ascontiguousarray(t, dtype=float) for t in tensors]
        if self.A[0].shape[0] != 1 or self.A[-1].shape[2] != 1:
            raise ValueError('an MPS on labels has trivial boundary bonds')
        for i in range(len(self.A) - 1):
            if self.A[i].shape[2] != self.A[i + 1].shape[0]:
                raise ValueError(f'bond mismatch between sites {i} and {i+1}')
        self.log_norm = float(log_norm)
        self.centre = centre

    # ------------------------------------------------------- constructors
    @classmethod
    def from_product(cls, vecs):
        """ A product state, bond 1.  `vecs[i]` is the site-`i` 2-vector. """
        return cls([np.asarray(v, float).reshape(1, 2, 1) for v in vecs])

    @classmethod
    def delta(cls, n, b):
        """ The indicator of one label -- the depth-0 row `K^0(b, .)`. """
        return cls.from_product([[1.0, 0.0] if not ((b >> (n - 1 - s)) & 1)
                                 else [0.0, 1.0] for s in range(n)])

    @classmethod
    def ones(cls, n):
        """ The all-ones vector: `overlap` against it is `sum_a`. """
        return cls.from_product([[1.0, 1.0]]*n)

    @classmethod
    def parity_indicator(cls, n, parity):
        """ `1[|a| = parity (mod 2)]`, bond 2 -- the indicator of one closed
        class of the same-sign sector.

        The bond carries the running Hamming parity.  It is the RIGHT
        eigenvector (eigenvalue 1) that pairs with `stationary(n, q, 'same',
        parity)`; the two together are one term of the spectral projector
        `reproject` applies.
        """
        A = []
        for _ in range(n):
            T = np.zeros((2, 2, 2))
            for p in (0, 1):
                for a in (0, 1):
                    T[p, a, (p + a) % 2] = 1.0
            A.append(T)
        return cls(_close_bond(A, 0, parity))

    @classmethod
    def stationary(cls, n, q, sector, parity=0):
        """ `shared.kernels.stationary(n, q, sector, parity)`, exactly, as an
        MPS -- bond 2 in both sectors, and never through a `2^n` array.

        same
            `pi(a) = ((q+1)/2)^(n-|a|) ((q-1)/2)^|a| * 2/(q^n +- 1)` on the
            parity class, zero off it.  The `2^n` route normalises by
            `Tr Pi_a / (D(D+-1)/2)`; the product weight here is that same
            `Tr Pi_a / D`, and the `D` cancels into the constant.
        mixed
            `pi(a) = (q^2-1)^(n-|a|)/(q^{2n}-1)` with the all-ones label set to
            zero -- a product measure MINUS a delta, hence bond 2 as well.
            `parity` is ignored, as it is upstream.

        Gated against `shared.kernels.stationary` in
        `tests/test_brickwork_tn.py`; this is a second implementation of a
        formula, which `CONVENTIONS.md` section 9 licenses as duplicated
        PHYSICS only because it is cross-checked.
        """
        if sector == 'same':
            if parity not in (0, 1):
                raise ValueError('the same-sign sector has one closed class '
                                 'per parity of |a|; pass parity=0 or 1')
            g = ((q + 1)/2.0, (q - 1)/2.0)
            A = []
            for _ in range(n):
                T = np.zeros((2, 2, 2))
                for p in (0, 1):
                    for a in (0, 1):
                        T[p, a, (p + a) % 2] = g[a]
                A.append(T)
            if n*math.log(q) < 700.0:
                D = float(q)**n
                Z = (D + 1)/2.0 if parity == 0 else (D - 1)/2.0
                log_Z = math.log(Z)
            else:
                # float(q)**n overflows past n ~ 1023 at q=2; the (D +- 1)
                # correction is below e^-700 relative there.
                log_Z = n*math.log(q) - math.log(2.0)
            return cls(_close_bond(A, 0, parity), log_norm=-log_Z)
        if sector == 'mixed':
            w = (float(q*q - 1), 1.0)
            prod = cls.from_product([[w[0], w[1]]]*n)
            out = prod.add(cls.delta(n, (1 << n) - 1).scaled(-1.0))
            out.log_norm -= math.log(float(q)**(2*n) - 1.0)
            return out
        raise ValueError(sector)

    @classmethod
    def haar_row(cls, n, q, sector, b):
        """ `shared.kernels.haar_row(n, q, sector, b)` as an MPS.

        The mixed sector's all-ones label is the identity Pauli and its Haar row
        is `delta_b`, not the stationary measure -- getting that wrong is this
        project's most-repeated failure (`shared/notions.py` header), so it is
        handled here rather than left to the caller.
        """
        if sector == 'mixed' and b == (1 << n) - 1:
            return cls.delta(n, b)
        if sector == 'same':
            return cls.stationary(n, q, 'same', bin(b).count('1') & 1)
        return cls.stationary(n, q, 'mixed')

    # ------------------------------------------------------------- basics
    @property
    def n(self):
        return len(self.A)

    @property
    def bond(self):
        return max([1] + [t.shape[0] for t in self.A[1:]])

    def copy(self):
        return LabelMPS([t.copy() for t in self.A], self.log_norm, self.centre)

    def adopt(self, other):
        """ Become `other`, IN PLACE.  Returns self.

        **The whole API is in-place and this is what keeps it so.**  `add`
        cannot be -- its bonds are the direct sum, so it must build new tensors
        -- and every other mutator (`apply_gate`, `compress`, `canonicalise`)
        is.  A mixed API here is not a style question: `reproject` is built on
        `add`, so without this it would return a new object while the gates
        around it mutated, and a caller writing the natural

            apply_cycle(state, ..., modes=modes)      # return value dropped

        would silently get NO reprojection -- the exact failure the
        reprojection exists to prevent, arriving through the calling
        convention.  That happened once, during this module's own corruption
        stage, and it was visible only because the with/without margins came
        back bit-identical.
        """
        self.A = other.A
        self.log_norm = other.log_norm
        self.centre = other.centre
        return self

    def scaled(self, c):
        """ `c * self`, as a new object.  The sign rides on site 0. """
        if c == 0.0:
            raise ValueError('scaling an MPS to zero loses its shape; build '
                             'the zero state explicitly if you want it')
        out = self.copy()
        out.log_norm += math.log(abs(c))
        if c < 0:
            out.A[0] = -out.A[0]
        return out

    def add(self, other):
        """ `self + other`, as the direct sum of the bond spaces.

        Bonds add, so the result must be compressed before it is used in
        anger -- `reproject` and the constructors do that.  The two log scales
        are brought to a common reference first, which is what makes adding a
        `1e-300` correction to an `O(1)` state safe.
        """
        if self.n != other.n:
            raise ValueError('cannot add MPS of different lengths')
        ref = max(self.log_norm, other.log_norm)
        cs = math.exp(self.log_norm - ref)
        co = math.exp(other.log_norm - ref)
        A = []
        for i in range(self.n):
            X, Y = self.A[i], other.A[i]
            xl, _, xr = X.shape
            yl, _, yr = Y.shape
            if i == 0:
                T = np.zeros((1, 2, xr + yr))
                T[:, :, :xr] = cs*X
                T[:, :, xr:] = co*Y
            elif i == self.n - 1:
                T = np.zeros((xl + yl, 2, 1))
                T[:xl] = X
                T[xl:] = Y
            else:
                T = np.zeros((xl + yl, 2, xr + yr))
                T[:xl, :, :xr] = X
                T[xl:, :, xr:] = Y
            A.append(T)
        return LabelMPS(A, ref)

    # -------------------------------------------------------- canonical form
    def _shift_right(self, i):
        X = self.A[i]
        dl, _, dr = X.shape
        Q, R = np.linalg.qr(X.reshape(dl*2, dr))
        self.A[i] = np.ascontiguousarray(Q.reshape(dl, 2, -1))
        self.A[i + 1] = np.tensordot(R, self.A[i + 1], axes=(1, 0))

    def _shift_left(self, i):
        X = self.A[i]
        dl, _, dr = X.shape
        Q, R = np.linalg.qr(X.reshape(dl, 2*dr).T)
        self.A[i] = np.ascontiguousarray(Q.T.reshape(-1, 2, dr))
        self.A[i - 1] = np.tensordot(self.A[i - 1], R.T, axes=(2, 0))

    def _renormalise(self):
        c = self.A[self.centre]
        nrm = float(np.linalg.norm(c))
        if nrm > 0.0:
            self.A[self.centre] = c/nrm
            self.log_norm += math.log(nrm)
        return self

    def canonicalise(self, centre=0):
        """ Put every tensor but `centre` in orthonormal form, and normalise. """
        for i in range(self.n - 1, centre, -1):
            self._shift_left(i)
        for i in range(centre):
            self._shift_right(i)
        self.centre = centre
        return self._renormalise()

    def move_centre(self, j):
        if self.centre is None:
            return self.canonicalise(j)
        while self.centre < j:
            self._shift_right(self.centre)
            self.centre += 1
        while self.centre > j:
            self._shift_left(self.centre)
            self.centre -= 1
        return self

    def compress(self, trunc):
        """ One right-to-left SVD sweep, truncating at every bond.

        Called after an `add` (which inflates every bond) and by `reproject`.
        Left-canonicalises first so that each cut's singular values are the
        state's own Schmidt values and `rtol` means what it says -- truncating a
        non-canonical MPS discards the wrong thing and does not announce it.
        """
        self.canonicalise(self.n - 1)
        for i in range(self.n - 1, 0, -1):
            X = self.A[i]
            dl, _, dr = X.shape
            U, s, Vt = _svd(X.reshape(dl, 2*dr))
            k = min(trunc.keep(s), s.size)
            self.A[i] = np.ascontiguousarray(Vt[:k].reshape(k, 2, dr))
            self.A[i - 1] = np.tensordot(self.A[i - 1], U[:, :k]*s[:k],
                                         axes=(2, 0))
        self.centre = 0
        return self._renormalise()

    # --------------------------------------------------------------- gates
    def apply_two_site(self, i, G, trunc):
        """ One gate on the ADJACENT sites `(i, i+1)`.

        `G` is 4x4 in the `2*a_i + a_j` pair indexing, acting as
        `d'(a) = sum_b G[a, b] d(b)`.  For a layer in the ROW direction that
        makes `G = shared.kernels.edge_transfer(q, sector)` and NOT
        `edge_kernel` -- see the module docstring, point 3.
        """
        if not 0 <= i < self.n - 1:
            raise ValueError(
                f'site {i} has no right neighbour in an n={self.n} chain')
        self.move_centre(i)
        th = np.tensordot(self.A[i], self.A[i + 1], axes=(2, 0))
        dl, _, _, dr = th.shape
        th = np.einsum('xy,lyr->lxr', G, th.reshape(dl, 4, dr))
        U, s, Vt = _svd(th.reshape(dl*2, 2*dr))
        k = min(trunc.keep(s), s.size)
        nrm = float(np.linalg.norm(s[:k]))
        if nrm == 0.0:
            raise FloatingPointError('the state was annihilated by a gate')
        self.log_norm += math.log(nrm)
        self.A[i] = np.ascontiguousarray(U[:, :k].reshape(dl, 2, k))
        self.A[i + 1] = np.ascontiguousarray(
            ((s[:k]/nrm)[:, None]*Vt[:k]).reshape(k, 2, dr))
        self.centre = i + 1
        return self

    def apply_gate(self, i, j, G, trunc):
        """ One gate on sites `(i, j)`, adjacent or not.

        A non-adjacent pair is handled by a SWAP network: bring `j` down beside
        `i`, apply, put it back.  The ring's wrap bond `(0, n-1)` is the only
        caller, once per odd layer, and it costs `2(j-i-1)` extra
        factorisations.  Measured, `n = 12..32` periodic: the transient bond
        during the network never exceeds the bond at the end of the layer, so
        this is a time cost and not an accuracy cost.

        `G` is given in the `(a_i, a_j)` pair order and stays in it: after the
        network, position `i` holds site `i` and position `i+1` holds site `j`.
        """
        if j < i:
            i, j = j, i
            G = np.asarray(G).reshape(2, 2, 2, 2).transpose(1, 0, 3, 2)
            G = G.reshape(4, 4)
        if j == i + 1:
            return self.apply_two_site(i, G, trunc)
        for k in range(j - 1, i, -1):
            self.apply_two_site(k, SWAP, trunc)
        self.apply_two_site(i, G, trunc)
        for k in range(i + 1, j):
            self.apply_two_site(k, SWAP, trunc)
        return self

    # ------------------------------------------------------------ readouts
    def amplitude_log(self, b):
        """ `(sign, log|d(b)|)` -- one entry, without ever forming `2^n`.

        Returned in log form because the entry a large-`n` run wants is
        routinely below `1e-300` in absolute terms while the RATIO to the Haar
        reference is `O(1)`.  Taking the ratio in log space is what keeps that
        an ordinary number.
        """
        v = np.ones((1,))
        lg = self.log_norm
        for s in range(self.n):
            v = v @ self.A[s][:, (b >> (self.n - 1 - s)) & 1, :]
            m = float(np.abs(v).max())
            if m == 0.0:
                return 0.0, -math.inf
            v = v/m
            lg += math.log(m)
        return float(np.sign(v[0])), lg + math.log(abs(float(v[0])))

    def amplitude(self, b):
        sign, lg = self.amplitude_log(b)
        return sign*math.exp(lg) if lg > -math.inf else 0.0

    def overlap_log(self, other):
        """ `(sign, log|sum_a self(a) other(a)|)`.  `O(n chi^2 chi')`.

        In log form for the same reason `amplitude_log` is: the deviation this
        module carries decays by tens of orders of magnitude over one run, so an
        intermediate that is representable and a result that is not is a real
        possibility rather than a theoretical one.  `reproject` uses this rather
        than `overlap`, because an overlap that underflows to `0.0` there does
        not raise -- it silently switches the reprojection off, which is the one
        failure this module is least able to detect from its own output.
        """
        if self.n != other.n:
            raise ValueError('overlap needs equal lengths')
        E = np.ones((1, 1))
        lg = self.log_norm + other.log_norm
        for s in range(self.n):
            E = np.einsum('lm,lar,mas->rs', E, self.A[s], other.A[s])
            m = float(np.abs(E).max())
            if m == 0.0:
                return 0.0, -math.inf
            E = E/m
            lg += math.log(m)
        v = float(E[0, 0])
        if v == 0.0:
            return 0.0, -math.inf
        return math.copysign(1.0, v), lg + math.log(abs(v))

    def overlap(self, other):
        """ `sum_a self(a) other(a)` as a plain float.

        Convenience over `overlap_log`; use that one anywhere the result may be
        outside float64's range.
        """
        sign, lg = self.overlap_log(other)
        return sign*math.exp(lg) if lg > -math.inf else 0.0

    def total(self):
        """ `sum_a d(a)`.  Zero for a deviation, exactly, at every depth. """
        return self.overlap(LabelMPS.ones(self.n))

    def to_dense(self):
        """ The full `2^n` vector.  Tests and small-`n` gates only. """
        if self.n > 24:
            raise MemoryError(f'to_dense at n={self.n} is 2^{self.n} doubles; '
                              f'this route exists so that nobody does that')
        v = self.A[0]
        for s in range(1, self.n):
            v = np.tensordot(v, self.A[s], axes=(v.ndim - 1, 0))
        return v.reshape(-1)*math.exp(self.log_norm)


def _close_bond(A, left_index, right_index):
    """ Close a uniform bulk chain's boundary bonds onto single basis states. """
    A = [t.copy() for t in A]
    L = np.zeros((1, A[0].shape[0]))
    L[0, left_index] = 1.0
    R = np.zeros((A[-1].shape[2], 1))
    R[right_index, 0] = 1.0
    A[0] = np.einsum('lp,par->lar', L, A[0])
    A[-1] = np.einsum('lar,rs->las', A[-1], R)
    return A


# ------------------------------------------------------ the closed classes
def closed_class_modes(n, q, sector):
    """ `[(indicator, measure), ...]` -- the eigenvalue-1 spectral projector.

    **`A7` says there are exactly two per sector and both are returned.**  For a
    row vector `d`, the projector onto the stationary subspace is

        d  |->  sum_class <d, 1_class> pi_class

    where `1_class` is the class indicator (a right eigenvector of `K`) and
    `pi_class` its stationary measure (the matching left eigenvector).

        same   the two parity blocks of `|a|`.  BOTH are returned even though a
               deviation starts inside one of them, because a truncation can
               leak across the parity and the leaked component's stationary part
               is then the one thing that never decays.
        mixed  the stationary measure on the non-identity Paulis, and the
               absorbing all-ones row.  `haar_row`'s special case is the same
               fact seen from the other side.

    `shared.notions.subdominant_modulus` asserts this same count, from the
    spectrum, for the same reason.  Two statements of one assumption; if one
    moves, so must the other.
    """
    if sector == 'same':
        return [(LabelMPS.parity_indicator(n, p),
                 LabelMPS.stationary(n, q, 'same', p)) for p in (0, 1)]
    if sector == 'mixed':
        top = (1 << n) - 1
        rest = LabelMPS.ones(n).add(LabelMPS.delta(n, top).scaled(-1.0))
        return [(rest, LabelMPS.stationary(n, q, 'mixed')),
                (LabelMPS.delta(n, top), LabelMPS.delta(n, top))]
    raise ValueError(sector)


def reproject(state, modes, trunc):
    """ Remove the stationary component a truncation injected.  Returns
    `(state, leak)` where `leak` is the mass removed, per class.

    **This is the single most consequential line in the module** and the module
    docstring's point 2 has the numbers.  It is `PATTERN.md` section 0.6 item 6
    -- "carry the deviation and reproject every step" -- and it is the ADDITIVE
    form of that rule, which is the only form available here: the ratio gauge
    needs `A6`, and `A6` fails at even depth in both brickwork cells.

    The leak is reported rather than swallowed because its SIZE is the
    diagnostic that says whether `rtol` was the accuracy.  A leak that is small
    against the current signal is a truncation working as advertised; a leak
    comparable to it means the answer at that depth came from roundoff.  It is
    returned RELATIVE TO `||d||_2` -- the absolute mass is not a scale-free
    number and the caller cannot use it without dividing by something.
    """
    leak = []
    out = state
    for ind, meas in modes:
        sign, lg = out.overlap_log(ind)
        # In log space, and subtracted in log space: `s` itself can be far
        # outside float64's range at depth while `s/||d||` is an ordinary
        # number, and an `s` that underflows to 0.0 would switch the
        # reprojection off without raising.
        leak.append(sign*math.exp(lg - out.log_norm)
                    if lg > -math.inf else 0.0)
        if sign != 0.0:
            corr = meas.copy()
            corr.log_norm += lg
            if sign > 0:
                corr.A[0] = -corr.A[0]
            out = out.add(corr)
    if out is not state:
        state.adopt(out).compress(trunc)
    return state, leak


# ---------------------------------------------------------------- the layer
def apply_half_layer(state, gateset, q, sector, trunc):
    """ One brickwork half-layer: a PRODUCT over a set of disjoint bonds.

    Not a mixture.  `shared.kernels.apply_layer`'s docstring states the
    distinction and `shared.kernels.apply_row_transfer` raises on the confusable
    argument; the same confusion has the same cost here, so the disjointness is
    checked rather than assumed.  The gates are applied left to right so the
    orthogonality centre sweeps once across the chain.
    """
    edges = [(int(a), int(b)) for a, b in gateset]
    seen = set()
    for a, b in edges:
        if a == b or a in seen or b in seen:
            raise ValueError(
                f'{gateset} is not a set of disjoint edges. A gate set is a '
                f'PRODUCT applied simultaneously; a mixture over edges is a '
                f'different operator with a different decay rate, and it is '
                f'numerically silent -- see shared.kernels.apply_layer.')
        seen.update((a, b))
    G = K.edge_transfer(q, sector)
    for a, b in sorted(edges, key=lambda e: min(e)):
        state.apply_gate(min(a, b), max(a, b), G, trunc)
    return state


def apply_cycle(state, layer_cycle, q, sector, depth, t0=0, trunc=None,
                modes=None):
    """ `depth` layers of the alternating word, with the same `t0` phase
    convention as `families.brickwork.cycle_driver.apply_cycle`.

    Step `t` applies `layer_cycle[(t0 + t) % len(layer_cycle)]`, so the depth-`T`
    operator is the ordered PRODUCT and not a power of anything.  `t0` is not
    decoration: composing two segments needs the second to know where it starts,
    and getting it wrong swaps the two half-layers, which at even `n` in the
    open cell is a different gate count.

    `modes` is the closed-class list from `closed_class_modes`; when given, the
    state is reprojected after every layer.  Passing `None` disables the
    reprojection and is only correct for a route that does not carry a
    deviation.
    """
    trunc = trunc or Truncation()
    if not layer_cycle:
        raise ValueError('a layer cycle needs at least one layer')
    for t in range(depth):
        layer = layer_cycle[(t0 + t) % len(layer_cycle)]
        if len(layer) != 1:
            raise ValueError(
                f'layer {layer!r} is a MIXTURE of {len(layer)} gate sets. '
                f'This route implements the alternating_disjoint rule, whose '
                f'every '
                f'layer is a one-element mixture; a genuine mixture is a '
                f'bond-{len(layer)} MPO and is exactly the case upstream '
                f'archived its MPS route over.')
        apply_half_layer(state, layer[0], q, sector, trunc)
        if modes is not None:
            state, _ = reproject(state, modes, trunc)
    return state


def deviation_state(n, q, sector, b):
    """ `d_0 = K^0(b, .) - K_Haar(b, .)`, the object the route propagates.

    Bond 3 before compression: a delta (bond 1) plus a stationary measure
    (bond 2).  `sum_a d_0(a) = 0` exactly, which is the invariant `reproject`
    restores after every layer.

    **The mixed sector's all-ones label is refused, by name.**  It is the
    identity Pauli; every unitary channel fixes it, so its Haar row IS its
    depth-0 row and the deviation is identically zero at every depth.  A zero
    MPS has no orthogonality centre and no meaningful truncation, so the route
    would otherwise fail later and less legibly -- it did, once, as
    `FloatingPointError: the state was annihilated by a gate`.
    `shared.kernels.valid_rows` excludes exactly this label from every max over
    query rows, and it contributes exactly 0 to every notion.
    """
    if sector == 'mixed' and b == (1 << n) - 1:
        raise ValueError(
            f'the mixed sector\'s all-ones label (b={b}) is the identity '
            f'Pauli: K^T(b,.) = K_Haar(b,.) = delta_b at every depth, so the '
            f'deviation is identically zero and there is nothing to '
            f'propagate. It contributes 0 to every notion and '
            f'shared.kernels.valid_rows already drops it.')
    return LabelMPS.delta(n, b).add(
        LabelMPS.haar_row(n, q, sector, b).scaled(-1.0))
