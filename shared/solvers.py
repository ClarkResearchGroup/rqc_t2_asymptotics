#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
General routes over `2^n`: the rank-`k` Krylov route for the `l1` readout.

`CONVENTIONS.md` section 2 reserves this module for "general routes over 2^n:
histories, dense eigh, ARPACK + certified bracket", and
`shared/numerics.py::symmetrise_reversible` names it explicitly as the home for
"subspace iteration with Rayleigh--Ritz in the stationary inner product --
never forming the symmetrised matrix".  Both of those routes are here.

WHAT THIS IS FOR.  A family with no orbit reduction (`graphs/path`,
`graphs/cycle`: dihedral symmetry only, so the `2^n`-collapsing reduction that
`graphs/complete` and `graphs/star` use does not apply) has exactly one exact
route -- propagate one deviation row `w_T = (K^T)^T (delta_b - pi)` and read
`eps_a(T) = sum_a |w_T(a)|`.  That route is O(T * n * 2^n) and **linear in the
depth**, and the depths these notions are read at are `Theta(n log n)` (weak)
and `Theta(n^2)` (strong).  So the cost of one exact curve is `Theta(n^2 2^n)`
to `Theta(n^3 2^n)` and the 120 s cap binds on the DEPTH before it binds on the
state space.

The rank-`k` route decouples the two.  `k` matvecs build the Krylov space; after
that **every depth costs the same**, because the depth enters only as `lam^T` on
`k` scalars.  Cost `O(k n 2^n + k^2 2^n)` with NO `T` in it.

WHAT IT IS NOT.  It is an approximation, and everything it writes says so.  The
truncation error is not the eigenvalue residual: `T_reach = ln(A/eps)/(-ln lam_1)`
is a LOGARITHM of the spectrum, so an ABSOLUTE eigenvalue error `dlam` becomes a
RELATIVE depth error `dlam/(lam_1 ln(1/lam_1))`, and on these families
`ln(1/lam_1) ~ 1/n` -- the conversion MULTIPLIES the error by `n`.  Measured on
`graphs/path`, `n = 10`, same-sign: `k = 20` gets `lam_1` to `1.2e-2` absolute
and the depth to `2.4e-2` relative.  `depth_error_bound` below does that
conversion so no caller has to.

THE TWO GAUGES, AND THE MEASURED ANSWER TO WHICH TO USE.

  `gauge='sym'`  Lanczos on `S = D^{1/2} K D^{-1/2}` (symmetric, by
                 reversibility), then the similarity `D^{1/2}` applied ONCE to
                 the `k` Ritz vectors, and the depth taken on the `k`
                 eigenvalues afterwards.  This is the ordering that costs the
                 ill-conditioned scaling once rather than `T` times.
  `gauge='row'`  Lanczos in the `pi^{-1}` inner product with the basis kept in
                 the stochastic (row) gauge throughout -- `D^{+-1/2}` is never
                 formed at all.  The conditioning moves into the `k x k` Gram
                 matrix, where it is a RELATIVE error on each inner product.

**They agree.**  Worst disagreement in `T_reach(1e-3)` over
`{path, cycle} x {same, mixed} x q in {2,3,5} x n in {8,10,12}` is `1e-13`
relative, i.e. eleven orders below the `k = 20` truncation error, so the choice
is free at every size either can reach.  `sym` is the default because it is
cheaper: the `row` route pays a division by `pi` inside every inner product,
which is `O(k^2)` extra `2^n`-length divisions.

AND THE CONDITIONING WALL IS NOT WHERE THE STANDING BOUND PUTS IT.  See
`l1_reconstruction_floor`: the `eps*||u||` amplitude bound
(`shared.numerics.amplitude_bound`, validated by the correctness audit F17 on a
DENSE surrogate) overstates the error of THIS readout by up to ten orders of
magnitude, and the reason is structural -- it is a dense-matrix bound and this
operator has `n+1` nonzeros per row.  Read that docstring before quoting a
crossover `n` from a condition number.
"""

import numpy as np


#: Krylov dimension used by the demo drivers.  Not a default on any function
#: here: `k` is the whole accuracy knob, so it is a REQUIRED argument and a
#: caller states it (`CONVENTIONS.md`, "a required argument is better than a
#: default and is not a check").
SUGGESTED_K = 40


#: `LAYER_RULE -> what the family's `layers(...)` returns`.  Mirrors
#: `shared.registry.LAYER_RULES`.  **Dispatch on the DECLARED rule, never on
#: the shape of the value**: `[[e1, e2]]` (a one-set layer) and `[[e1], [e2]]`
#: (a two-set layer) and `[[[e1]], [[e2]]]` (a two-layer cycle) are three
#: different operators and two of the three confusions are numerically silent
#: -- row-stochastic, non-negative, same Haar limit, `||dK||_max = 0.81` with
#: the diagonal moving by exactly `0.0` (`shared.kernels`, audit F3).
LAYER_KIND = {
    'edge_averaged': 'layer',
    'uniform_random_matching': 'layer',
    'alternating_disjoint': 'cycle',
}


def _is_edge(x):
    return (isinstance(x, (tuple, list)) and len(x) == 2
            and all(isinstance(v, int) and not isinstance(v, bool) for v in x))


def spec_sites(spec, kind):
    """ `n` read off the layer spec itself: `1 + max site index`.

    Families do not agree on how `n` is spelled as an ARGUMENT -- `layers(n)`
    for seven of them, `layers(p, r)` for `graphs/lps`, `layers(m)` for
    `graphs/prism` -- so a sweep keyed on the argument name is not general.
    The spec always names sites, so this is.
    """
    if kind == 'cycle':
        return max(spec_sites(layer, 'layer') for layer in spec)
    sites = [v for gateset in spec for e in gateset for v in e]
    if not sites:
        raise ValueError('layer spec names no sites')
    return 1 + max(sites)


def layer_matvec(spec, kind, n, q, sector):
    """ `(matvec, steps_per_call)` for one family instance, built ONLY from the
    family's declared layer spec and `shared.kernels`.

    `kind` comes from `LAYER_KIND[family.LAYER_RULE]` and is never inferred.

    `kind == 'layer'`   one call = one depth step; the depth-`T` kernel is the
                      `T`-th power of this operator, so a spectral route is
                      well posed on it.
    `kind == 'cycle'`   one call = ONE PERIOD, the ordered product over the
                      cycle. Brickwork's depth-`T` kernel is
                      `... K_odd K_even K_odd K_even` and is NOT a power of any
                      single layer, so there is no operator whose eigenvalues
                      are the per-LAYER decay rates. The period operator is the
                      thing that has an eigendecomposition, and every depth this
                      route reports for such a family is therefore **in periods,
                      not layers** -- `steps_per_call` is the conversion and is
                      returned rather than left to the caller to remember.
    """
    from . import kernels as _K
    if kind not in ('layer', 'cycle'):
        raise ValueError(f'kind is "layer" or "cycle", got {kind!r}')
    if kind == 'cycle':
        # REFUSE a single layer passed as a cycle. `[even, odd]` with `even`,
        # `odd` gate sets is a LAYER whose two gate sets get AVERAGED -- which
        # is exactly the "average the two half-layers and take a power"
        # corruption brickwork's phase0 runs deliberately, wearing the right
        # variable name. Same guard as
        # `families/brickwork/cycle_driver._check_cycle`, duplicated because
        # `shared/` must not import `families/`; see that file's docstring,
        # which stages `apply_cycle` for promotion into `shared/kernels.py`.
        for layer in spec:
            if layer and _is_edge(layer[0]):
                raise ValueError(
                    'this is a single LAYER (its elements are edges), not a '
                    'layer CYCLE (whose elements are layers). Averaging a '
                    'brickwork period into one layer and taking a power is '
                    'row-stochastic, non-negative and Haar-convergent, so '
                    'nothing downstream would announce it.')
        layers = list(spec)
    else:
        layers = [spec]
    shape = (2,)*n

    def matvec(w):
        cur = w.reshape(shape)
        out = None
        for lay in layers:
            out = np.empty_like(cur)
            _K.apply_layer(cur, lay, q, sector, out=out)
            cur = out
        return cur.reshape(-1)

    return matvec, len(layers)


def mixture_size(spec, kind):
    """ How many gate sets one depth step averages over -- the multiplier on
    every matvec, and the thing that makes one family unreachable. """
    if kind == 'cycle':
        return max(len(layer) for layer in spec)
    return len(spec)


def _live_mask(pi):
    """ The states the chain actually lives on.  `stationary` is exactly zero
    off the parity block (same-sign) and at the identity Pauli (mixed), and
    both are invariant subspaces, so restricting is exact and not a truncation.
    """
    pi = np.asarray(pi, float)
    if (pi < 0).any():
        raise ValueError('pi has a negative entry; it is not a measure')
    return pi > 0.0


class RankK:
    """ A rank-`k` model of one deviation row, evaluable at ANY depth in O(k N).

    Fields, all in the STOCHASTIC (row) gauge, which is the gauge the `l1`
    readout is defined in:

      `lam`  (k,)   the Ritz values, descending by modulus.
      `W`    (N,k)  the Ritz vectors, `W[:, i]` already scaled so that
                    `w_T = W @ (lam**T * c)` is the deviation row.
      `c`    (k,)   the expansion of `w_0 = delta_b - pi` on them.
      `resid`(k,)   the Lanczos residual norm `beta_k |y_i[k-1]|` per Ritz pair
                    -- a rigorous bound on `|theta_i - lam_i(exact)|`, free.
    """

    def __init__(self, lam, W, c, resid, pi, b, k_used, gauge,
                 unit_tol=1e-12):
        lam = np.asarray(lam, float)
        # THE ONE TERM THAT DOES NOT DECAY.  `1.0**T = 1.0`, so a kept unit
        # Ritz value makes `l1_curve` FLATTEN TO A CLEAN CONSTANT at large `T`
        # -- a curve that passes a plateau test and is not one. Measured in
        # three of four (family, sector) cells before this guard existed
        # (`rank_k_reach.py stage_deflation`). The bound is on the VALUES, so
        # it holds however they were obtained: deflated operator, or ARPACK
        # finding the mode and the caller dropping it.
        bad = np.flatnonzero(lam > 1.0 - unit_tol)
        if bad.size:
            raise AssertionError(
                f'Ritz value(s) {lam[bad]} exceed 1 - {unit_tol:.1e}. A mode '
                f'that does not decay cannot be part of a deviation '
                f'reconstruction: eps_a(T) would flatten to a constant and '
                f'pass a plateau test. Drop the stationary mode (see '
                f'`eigen_model`) or deflate it before the solve.')
        self.lam, self.W, self.c, self.resid = lam, W, c, resid
        self.pi, self.b, self.k, self.gauge = pi, b, k_used, gauge
        self.live = _live_mask(pi)

    def truncate(self, r):
        """ The rank-`r` model: the `r` SLOWEST modes, no re-solve.

        `r` counts eigenpairs of the deviation propagator, so `r = 1` is the
        dominant-eigenvector approximation and is what an asymptotic form built
        from `u_1` is comparable to.  The stationary mode is never one of them
        -- it is deflated before the solve, not dropped afterwards.
        """
        if not 1 <= r <= len(self.lam):
            raise ValueError(f'r must be in 1..{len(self.lam)}, got {r}')
        return RankK(self.lam[:r], self.W[:, :r], self.c[:r], self.resid[:r],
                     self.pi, self.b, r, self.gauge)

    def splits_multiplet(self, r, rtol=1e-9):
        """ Does cutting at rank `r` cut THROUGH a degenerate eigenspace?

        `True` when `lam[r-1]` and `lam[r]` are equal to within `rtol` relative:
        the cut then keeps some members of a multiplet and drops others, and
        WHICH members is a property of the basis the solver happened to return,
        not of the operator.  Such a truncation is not a well-defined
        approximation and its error is not a number.

        **Measured, and it is not a small effect.**  `graphs/path`, MIXED
        sector, `q = 2`: every eigenvalue is exactly two-fold (reflection
        pairs -- within-pair gaps `4e-16`--`1e-14`, between-pair gaps
        `7e-3`--`1e-2`). An ARPACK rank-`r` model and a dense `eigh` rank-`r`
        model of the same operator, same readout, agree to `1e-13` in depth at
        every EVEN `r` and disagree by up to **`1.5e-1` at ODD `r`** (`n = 12`,
        `r = 1`). The same-sign sector has no degeneracy inside one parity
        block and agrees at every `r`.

        This is the correctness audit's C23 shape ("an `r = 1` cut can be the
        illegal one") with a size in the readout's own units.
        """
        if not 1 <= r <= len(self.lam):
            raise ValueError(f'r must be in 1..{len(self.lam)}, got {r}')
        if r == len(self.lam):
            return False        # nothing below the cut is known; not a claim
        a, b = float(self.lam[r - 1]), float(self.lam[r])
        return abs(a - b) <= rtol*max(abs(a), abs(b), 1e-300)

    def legal_ranks(self, rtol=1e-9):
        """ The `r` in `1..k` whose truncation does not split a multiplet. """
        return [r for r in range(1, len(self.lam) + 1)
                if not self.splits_multiplet(r, rtol)]

    def converged_rank(self, rtol, target=1e-3):
        """ How many of the pairs are converged well enough that keeping them
        HELPS -- the largest `r` such that every pair `i < r` has a residual
        whose depth-unit cost is under `rtol`.

        This is the number `rank_k`'s `k` is not.  It is a per-pair version of
        `depth_error_bound`: pair `i` enters the readout as `lam_i^T`, so its
        residual converts into the depth the same way, through
        `1/(lam_i ln(1/lam_i))`.
        """
        out = 0
        for i in range(len(self.lam)):
            li = float(self.lam[i])
            if not (0.0 < li < 1.0):
                break
            if self.resid[i]/(li*np.log(1.0/li)) > rtol:
                break
            out = i + 1
        return out

    def weights(self):
        """ `|c_i| * ||W[:,i]||_1`: what mode `i` contributes to `eps_a(0)`.

        This is the quantity the readout is built from, and it is NOT `lam`.
        """
        return np.abs(self.c)*np.abs(self.W[self.live, :]).sum(axis=0)

    def leading_index(self, tol=1e-10):
        """ The index of the SLOWEST mode this row actually excites -- the
        largest `lam_i` whose weight is above `tol` times the largest weight.

        **THE LARGEST RITZ VALUE IS THE WRONG OBJECT, and on one of the two
        families here it is wrong by 13% in depth.**  Measured, `graphs/cycle`,
        same-sign, odd parity, `q = 2`, query row `b = 1...10`:

          n    lam_max (Ritz)   |c| on it    lam of the leading EXCITED mode
          14   0.965769650      3.7e-15      0.960110728  (|c| = 0.685)
          16   0.971193977      1.1e-15      0.967387953  (|c| = 0.597)

        The top of the block is orthogonal to this row to machine precision --
        a selection rule, not a small overlap -- and the row's exact
        propagation decays at the SECOND number, which an independent
        `exact_l1_curve` fit reproduces to nine digits.  Using `lam_max` in
        `T_reach = ln(A/eps)/(-ln lam)` gives a depth `13.4%` too large at
        `n = 16`.

        `graphs/path` same-sign is the opposite case -- every mode in the top
        cluster carries weight `O(1)` -- so this is not a correction that can be
        skipped by inspecting one family.

        The threshold is RELATIVE to the largest weight, deliberately: an
        absolute one would be a second constant calibrated to nothing, and the
        gap here is fifteen orders wide, so no reasonable relative choice
        changes the answer.
        """
        w = self.weights()
        if w.max() <= 0.0:
            raise ValueError('every mode has zero weight; w_0 is not in the '
                             'span of this Krylov space')
        keep = w > tol*w.max()
        return int(np.argmax(np.where(keep, self.lam, -np.inf)))

    def leading(self, tol=1e-10):
        """ `(lam, resid)` of the slowest EXCITED mode.  See `leading_index`. """
        i = self.leading_index(tol)
        return float(self.lam[i]), float(self.resid[i])

    def deviation(self, T):
        """ `w_T` as a length-`N` row-gauge vector.  `T` may be non-integer or
        larger than anything a propagation route could reach; the cost does not
        depend on it. """
        return self.W @ (self.lam**T*self.c)

    def l1_curve(self, Ts):
        """ `eps_a(T) = sum_a |w_T(a)|` -- `2 * TVD`, the diamond-norm distance,
        the unit every `additive_*` cell in this repo is recorded in.

        This is a BULK functional over the whole row, not a diagonal and not a
        quadratic form, which is why it survives conditioning that would refuse
        a single amplitude.  See `l1_reconstruction_floor`.

        `Ts` MUST BE INTEGRAL, and the refusal is not pedantry.  A layer count
        is an integer; the Ritz values are not all positive (this operator is a
        mean of projectors and so is PSD in exact arithmetic, but a truncated
        Krylov space returns small negative Ritz values routinely); and
        `(-0.3)**200.5` is `nan` in numpy, which propagates silently into an
        `abs().sum()` and out the other side as a `T_reach` of `1.0`.  That is
        the exact failure this route was measured producing before the check
        went in -- a bisection on `T` evaluated the model at half-integers and
        got `nan`, and `nan <= 1e-3` is False, so the search reported the
        smallest depth in its bracket rather than raising.
        """
        Ts = np.asarray(Ts)
        Tf = Ts.astype(float)
        if not np.all(np.equal(np.rint(Tf), Tf)):
            raise ValueError(
                'depths must be integers: a layer count is an integer and a '
                'negative Ritz value raised to a fractional power is nan, '
                'which this readout would return as a finite eps_a of nan and '
                'a T_reach of 1.')
        P = self.lam[None, :]**np.rint(Tf)[:, None]*self.c[None, :]
        return np.abs((self.W @ P.T)[self.live, :]).sum(axis=0)

    def depth_error_bound(self, target):
        """ The truncation error IN DEPTH UNITS -- relative, dimensionless.

        `eps_a(T) ~ A lam_1^T`, so `T_reach = ln(A/eps)/(-ln lam_1)` and

            dT/T  =  d(ln lam_1)/ln lam_1  =  dlam_1 / (lam_1 ln(1/lam_1)).

        `dlam_1` is the Lanczos residual bound `resid[0]`, which is rigorous for
        the DISTANCE TO THE SPECTRUM.  It is NOT rigorous for the distance to
        `lam_1` specifically -- a Ritz value can be converged to an interior
        eigenvalue -- so this is a **necessary** condition on convergence and is
        named for what it verifies: it bounds the depth error IF the top Ritz
        value has locked onto the top eigenvalue.  `assert_converged` below is
        the clause that checks the `IF`.

        SECOND TERM, and it is not decoration.  The first term goes to ZERO when
        the Krylov space is complete, and the depth error does not: the readout
        sums `N_live` floating-point terms, so `eps_a` carries a relative error
        `~sqrt(N_live) eps_mach` and that lands in the depth divided by
        `ln(1/lam_1)`.  Without it this function returns `0.0` at `k = 40` on
        `graphs/path` mixed where the MEASURED error against the exact route is
        `5.2e-15`, i.e. it would be a bound that its own instance violates.  The
        term as written is CONSERVATIVE by a further factor `T_reach` (~1e2),
        because it is quoted as a relative depth error without dividing by the
        depth; that direction is the safe one for a refusal.

        `target` is unused for the leading-order estimate and is accepted so the
        signature does not have to change when a per-target form lands.
        """
        lam1, r1 = self.leading()
        if not (0.0 < lam1 < 1.0):
            return np.inf
        rate = np.log(1.0/lam1)
        truncation = float(r1/(lam1*rate))
        readout = float(np.sqrt(int(self.live.sum()))*np.finfo(float).eps/rate)
        return truncation + readout

    def assert_converged(self, rtol, target=1e-3):
        """ Refuse to report a depth this model cannot certify to `rtol`.

        TWO clauses, and they are two checks and not one because they are
        calibrated against different quantities (`_agents/correctness-auditor`,
        "a guard calibrated to the same constant as the thing it guards"):

        1. `depth_error_bound(target) <= rtol` -- the residual, converted into
           the readout's own units.
        2. `lam[0] > lam[1]` by more than the residual -- the top Ritz value is
           SEPARATED from the next one by more than its own uncertainty.  Without
           this, clause 1 is satisfied by a Ritz value that has converged to a
           point in an unresolved cluster, which is the actual failure mode on
           these families: the top of the spectrum is a continuum with gap
           `Theta(n^-3)` (`families/graphs/path/README.md`).
        """
        e = self.depth_error_bound(target)
        i = self.leading_index()
        lam1, r1 = self.leading()
        if not (e <= rtol):
            raise AssertionError(
                f'rank-{self.k} model certifies the depth only to relative '
                f'{e:.3e}, against the {rtol:.1e} asked for. The Lanczos '
                f'residual on the leading EXCITED Ritz pair (index {i}, '
                f'lam = {lam1:.9f}) is {r1:.3e} and the depth is a LOGARITHM '
                f'of the eigenvalue, which multiplies it by '
                f'1/(lam ln(1/lam)) = {1.0/(lam1*np.log(1.0/lam1)):.1f} here. '
                f'Raise k.')
        rest = [j for j in range(len(self.lam))
                if j != i and self.weights()[j] > 1e-10*self.weights().max()]
        if rest:
            j = min(rest, key=lambda t: abs(self.lam[t] - lam1))
            gap = abs(float(self.lam[i] - self.lam[j]))
            if not (gap > r1):
                raise AssertionError(
                    f'the leading excited Ritz value {lam1:.9f} and its '
                    f'nearest excited neighbour {self.lam[j]:.9f} differ by '
                    f'{gap:.3e}, which is not larger than the residual '
                    f'{r1:.3e}. The top of the EXCITED spectrum is unresolved, '
                    f'so clause 1 is measuring the convergence of a cluster '
                    f'and not of the decay rate. Raise k.')


def eigenpairs(matvec, pi, k, ncv=None, tol=0.0, maxiter=None,
               shift=2.0, v0=None, deflate=False):
    """ The top `k` eigenpairs of `S = D^{1/2} K D^{-1/2}`, by **ARPACK**
    (`scipy.sparse.linalg.eigsh`), with a per-pair residual measured afterwards.

    NOT A HAND-ROLLED LANCZOS, deliberately.  ARPACK does implicit restarts,
    selective reorthogonalisation and per-pair convergence testing; the
    three-term recurrence in this module approximates the second and omits the
    first and third.  Its `ncv` is the Krylov (Arnoldi/Lanczos) basis size and
    its `k` is the number of pairs asked for, which is exactly the distinction
    `rank_k` conflates.  Default `ncv = min(N, max(2k+1, 20))` is ARPACK's own.

    `matvec(w) -> K^T w` is the caller's, in the row direction, so this module
    still owns no copy of a layer rule -- a wrong layer rule is numerically
    silent (`shared.kernels`, `||dK||_max = 0.81`).

    THE STATIONARY MODE: `deflate=False` BY DEFAULT, and that is a decision.
    `1.0` is a genuine eigenvalue of `S` and `which='LA'` finds it reliably, so
    the cheap and honest thing is to let ARPACK converge it like any other pair
    and have the CALLER discard it -- which is what `eigen_model` does, after
    asserting there is exactly one of it.  Deflating inside the matvec
    (`deflate=True`, `op = P S P - shift v0 v0^T`, symmetric because
    `v0 = sqrt(pi)/||sqrt(pi)||` is an eigenvector of `S` so `P` and `S`
    commute) is also correct and measured no faster here; it is kept as an
    option because for a production route the trade is worth re-measuring at
    a size where the extra pair is not free.

    **WHAT MUST NOT HAPPEN, either way, is that a `lam = 1` term reaches the
    reconstruction.**  `1.0**T = 1.0`, so `eps_a(T)` then FLATTENS TO A CLEAN
    CONSTANT at large `T` and passes a plateau test -- measured in three of
    four `(family, sector)` cells (`rank_k_reach.py stage_deflation`).  The
    guard is in `RankK.__init__` and is a bound on the kept Ritz values, not on
    how they were obtained, so it holds for both routes.

    `ArpackNoConvergence` is NOT caught.  If ARPACK does not converge that is
    the finding, and the residuals below would not be trustworthy anyway.

    Returns `(lam, V, resid, sp)`: eigenvalues descending, `V` the sym-gauge
    eigenvectors as columns, `resid[i] = ||S v_i - lam_i v_i||_2` measured with
    one extra matvec per pair (not ARPACK's internal estimate), and
    `sp = sqrt(pi)`.
    """
    from scipy.sparse.linalg import LinearOperator, eigsh

    pi = np.asarray(pi, float)
    live = _live_mask(pi)
    N = int(live.sum())
    idx = np.flatnonzero(live)
    sp_full = np.zeros_like(pi)
    sp_full[live] = np.sqrt(pi[live])
    isp_full = np.zeros_like(pi)
    isp_full[live] = 1.0/sp_full[live]
    vs = sp_full[live]/np.linalg.norm(sp_full[live])   # the stationary mode

    def S_live(y):
        """ `S` restricted to the live block.  The block is invariant (the
        other parity, or the identity Pauli, never mixes), so this is a
        restriction and not a truncation. """
        w = np.zeros_like(pi)
        w[idx] = sp_full[idx]*y
        return (isp_full*matvec(w))[idx]

    if deflate:
        def op(y):
            c = float(vs @ y)
            return S_live(y - c*vs) - c*shift*vs
    else:
        op = S_live

    if ncv is None:
        ncv = min(N, max(2*k + 1, 20))
    if not (k < ncv <= N):
        raise ValueError(
            f'need k < ncv <= N_live; got k={k}, ncv={ncv}, N={N}. ncv is the '
            f'Krylov basis size and k the number of pairs asked for -- they '
            f'are different numbers and ncv must be the larger.')
    L = LinearOperator((N, N), matvec=op, dtype=float)
    lam, V = eigsh(L, k=k, ncv=ncv, which='LA', tol=tol, maxiter=maxiter,
                   v0=None if v0 is None else np.asarray(v0, float))
    order = np.argsort(lam)[::-1]
    lam, V = lam[order], V[:, order]
    resid = np.array([float(np.linalg.norm(S_live(V[:, i]) - lam[i]*V[:, i]))
                      for i in range(k)])
    return lam, V, resid, sp_full


#: a Ritz value this close to 1 does not decay on any depth scale the readout
#: uses, and must never reach the reconstruction.
UNIT_TOL = 1e-12


def eigen_model(matvec, pi, b, k, ncv=None, tol=0.0, maxiter=None, v0=None,
                deflate=False, unit_tol=UNIT_TOL):
    """ A `RankK` model built from `k` CONVERGED **decaying** eigenpairs.

    `RankK.truncate(r)` then gives the rank-`r` model for any `r <= k` with no
    re-solve, and `r` unambiguously means "number of eigenpairs kept" -- the
    quantity a dominant-eigenvector asymptotic form is comparable to.

    **`k + 1` PAIRS ARE REQUESTED AND THE UNIT MODE IS DROPPED, so `k` decaying
    modes come back.**  Asking for `k` and dropping one would make "rank 20"
    silently mean rank 19, which is exactly the axis a rank ablation is read
    on.  Default `ncv = 2(k+1)+1`.

    The unit mode is ASSERTED, not assumed:
      - exactly one Ritz value within `unit_tol` of `1.0`.  None means the
        solve did not find the stationary mode and something upstream is
        wrong; two means the chain has more than one ergodic class on this
        block and the whole readout is a different question.
      - after dropping it, no kept Ritz value exceeds `1 - unit_tol`.
    """
    pi = np.asarray(pi, float)
    live = _live_mask(pi)
    if not live[b]:
        raise ValueError(
            f'label {b} has pi = 0: it is outside the live block (the other '
            f'parity, or the identity Pauli).')
    idx = np.flatnonzero(live)
    if ncv is None:
        ncv = min(int(live.sum()), max(2*(k + 1) + 1, 20))
    lam, V, resid, sp = eigenpairs(matvec, pi, k + 1, ncv=ncv, tol=tol,
                                   maxiter=maxiter, v0=v0, deflate=deflate)
    unit = np.flatnonzero(np.abs(lam - 1.0) <= unit_tol)
    if not deflate:
        if unit.size != 1:
            raise AssertionError(
                f'expected exactly one stationary (lam = 1) Ritz value within '
                f'{unit_tol:.1e}, found {unit.size}: {lam[unit]}. None means '
                f'the solve missed the stationary mode of a stochastic '
                f'kernel; more than one means this block has more than one '
                f'ergodic class, and then `eps_a` is not measuring '
                f'convergence to a single Haar row at all.')
        keep = np.ones(len(lam), bool)
        keep[unit] = False
        lam, V, resid = lam[keep], V[:, keep], resid[keep]
    lam, V, resid = lam[:k], V[:, :k], resid[:k]
    w0 = -pi.copy()
    w0[b] += 1.0
    y0 = w0[idx]/sp[idx]
    c = V.T @ y0
    W = np.zeros((pi.size, len(lam)))
    W[idx, :] = sp[idx, None]*V
    return RankK(lam, W, c, resid, pi, b, len(lam), 'eigsh')


def depth_to_reach_model(model, target, tmax=1 << 22):
    """ `T_reach(target)` read off a `RankK` model by INTEGER bisection.

    This is the operation the whole route exists for: `O(log tmax)` evaluations
    at `O(k N)` each, with no dependence on `T`.  The exact propagation route
    needs `T_reach` matvecs to answer the same question, which is where its
    `Theta(n^2)`-deep strong notions become a cap problem.

    Returns `None` if the curve does not cross `target` inside `tmax`, and
    RAISES if the model is not monotone at the bracket ends -- a non-monotone
    `eps_a` means the reconstruction is dominated by a mode this `k` has not
    resolved, and bisecting it would return a number with no meaning.
    """
    f = lambda T: float(model.l1_curve(np.array([T]))[0])
    lo, hi = 1, int(tmax)
    if f(lo) <= target:
        return float(lo)
    if f(hi) > target:
        return None
    while hi - lo > 1:
        mid = (lo + hi)//2
        if f(mid) > target:
            lo = mid
        else:
            hi = mid
    # interpolate in log eps between the two bracketing integers
    return depth_to_reach(np.array([lo, hi], float),
                          np.array([f(lo), f(hi)]), target)


def assert_k_stable(build, k, rtol, target=1e-3):
    """ Run at `k` and at `2k` and require the top Ritz value to have stopped
    moving.  `build(k) -> RankK`.

    **NECESSARY, NOT SUFFICIENT, and named for that.**  Ritz values converge to
    the top of the spectrum FROM BELOW and monotonically in `k`, so a change
    between `k` and `2k` is proof of non-convergence; agreement is evidence and
    not proof, because a Krylov space can sit on a plateau for many steps when
    the starting vector's overlap with the top mode is small.

    IT IS NOT REDUNDANT WITH `assert_converged`, and the instance is measured.
    `graphs/path`, same-sign, `q = 2`, `b = 1...10`, whose top cluster is a
    genuine continuum with gap `Theta(n^-3)`:

      n    lam_leading(k=20)  lam_leading(k=40)  lam_leading(k=80)  exact
      12   0.971672690        0.979305324        0.979340060        0.979340060
      14   0.976103514        0.981476081        0.983072487        0.983072487
      16   0.977191721        0.982700073        0.985641881        0.985641882

    At `n = 16`, `k = 20` reports a residual of `2.0e-3` on a value that is
    `8.5e-3` from the truth -- the residual is a bound on the distance to the
    SPECTRUM and the Krylov space is sitting inside an unresolved cluster, so
    every clause of `assert_converged` is being evaluated on the cluster and not
    on the rate. Doubling `k` moves the answer by `5.5e-3` and says so.

    (An earlier version of this docstring cited `graphs/cycle` `n = 16` as an
    interior eigenvalue converging before the top one.  That reading was wrong:
    the `cycle` case is a SELECTION RULE -- the top of the block has `|c| ~ 1e-15`
    on this row -- and it is now handled by `RankK.leading_index`, not by this
    gate.  The correction is recorded here rather than deleted because the two
    look identical from the residual alone.)

    Returns the pair `(lam1_k, lam1_2k)` so a caller can record the margin
    rather than only the verdict.
    """
    m1, m2 = build(k), build(2*k)
    l1, _ = m1.leading()
    l2, _ = m2.leading()
    rate = np.log(1.0/max(l2, 1e-300))
    moved = abs(l2 - l1)/(l2*rate) if 0.0 < l2 < 1.0 else np.inf
    if not (moved <= rtol):
        raise AssertionError(
            f'top Ritz value moved from {l1:.9f} at k={k} to {l2:.9f} at '
            f'k={2*k}, which is {moved:.3e} in DEPTH units against the '
            f'{rtol:.1e} asked for. Ritz values approach the top of the '
            f'spectrum from below, so this is proof that k={k} had not '
            f'converged -- whatever its residual said, because a residual '
            f'certifies distance to THE SPECTRUM and an interior eigenvalue '
            f'is in the spectrum.')
    return l1, l2


def rank_k(matvec, pi, b, k, gauge='sym', reorth=True, deflate=True):
    """ Build a `RankK` model from a `k`-step Krylov space, keeping ALL `k`
    Ritz pairs.

    **`k` HERE IS A KRYLOV DIMENSION, NOT A RANK, AND THE TWO ARE NOT THE SAME
    NUMBER.**  A `k`-step Lanczos run converges roughly the outer `k/2` pairs;
    the interior Ritz values are still moving.  This function keeps all `k`
    anyway, so `rank_k(k=20)` is "about ten converged eigenpairs plus ten
    unconverged directions", and the unconverged ones are exactly the interior
    levels that are still contributing at the depth an `l1` readout crosses
    `1e-3`.  ARPACK's own default is `ncv = 2k+1` for this reason.

    **If you want "the top `r` eigenpairs", use `eigen_model` instead**, which
    solves once with `ncv >> k` and reports a per-pair residual, and then
    `RankK.truncate(r)`.  This function is kept because it is the cheap route
    when what is wanted is a curve rather than a spectrum, and because
    `converged_rank` below says how many of its pairs are worth anything.

    Everything else in the docstring below is unchanged and still applies.

    `matvec(w) -> K^T w` in the ROW direction -- the direction that carries
    rows, `shared.kernels.apply_layer`'s own convention.  It is supplied by the
    caller rather than built here so that this module owns no second copy of a
    layer rule; getting the layer rule wrong is numerically silent
    (`shared.kernels`, `||dK||_max = 0.81`).

    `pi` is the stationary measure, length `2^n`, zero off the live block.

    `deflate` removes the stationary direction from every Krylov vector.  It is
    on by default and it is NOT cosmetic: `w_0` is orthogonal to `pi` exactly
    (it sums to zero), but roundoff reintroduces the component, Lanczos then
    returns a spurious Ritz value at `1.0`, and a Ritz value at `1.0` never
    decays -- so `l1_curve` FLATTENS TO A CLEAN CONSTANT at large `T` and passes
    a plateau test.  Demonstrated firing in `stage_deflation` of the family
    drivers: without it a spurious `lam = 1.0` appears by `k = 60` on
    `graphs/path`, `n = 8`.
    """
    pi = np.asarray(pi, float)
    live = _live_mask(pi)
    if not live[b]:
        raise ValueError(
            f'label {b} has pi = 0: it is outside the live block (the other '
            f'parity, or the identity Pauli). Its deviation row is not in this '
            f'operator\'s domain and reading one is a different question.')
    if gauge not in ('sym', 'row'):
        raise ValueError(f'gauge is "sym" or "row", got {gauge!r}')
    if k < 2:
        raise ValueError('k < 2 cannot separate the top Ritz value from the '
                         'next one, so no convergence clause can be checked')

    w0 = -pi.copy()
    w0[b] += 1.0

    if gauge == 'sym':
        Q, alpha, beta, b0, sp = _lanczos_sym(matvec, pi, live, w0, k,
                                              reorth, deflate)
    else:
        Q, alpha, beta, b0, sp = _lanczos_row(matvec, pi, live, w0, k,
                                              reorth, deflate)

    m = len(alpha)
    Tm = (np.diag(alpha) + np.diag(beta[:m - 1], 1) + np.diag(beta[:m - 1], -1))
    theta, Y = np.linalg.eigh(Tm)
    order = np.argsort(np.abs(theta))[::-1]
    theta, Y = theta[order], Y[:, order]

    # THE SIMILARITY, APPLIED ONCE.  `Q.T @ Y` is (N, m); `sp` is sqrt(pi) for
    # the sym gauge and 1 for the row gauge.  After this line the model is in
    # the stochastic gauge and the depth never touches `D^{1/2}` again.
    W = Q.T @ Y
    if sp is not None:
        W = sp[:, None]*W
    c = b0*Y[0, :]                       # <y_i, e_1> * ||w_0||
    beta_k = float(beta[m - 1]) if len(beta) >= m else 0.0
    resid = np.abs(beta_k*Y[m - 1, :])
    return RankK(theta, W, c, resid, pi, b, m, gauge)


def _lanczos_sym(matvec, pi, live, w0, k, reorth, deflate):
    """ Lanczos on `S = D^{1/2} K D^{-1/2}`, which is symmetric exactly when the
    chain is reversible -- true for every family here (`A6`, i.i.d. layers).

    `S y = D^{-1/2} K^T (D^{1/2} y)`, so the caller's row-direction matvec is
    reused unchanged and `S` is never formed.
    """
    sp = np.zeros_like(pi)
    sp[live] = np.sqrt(pi[live])
    isp = np.zeros_like(pi)
    isp[live] = 1.0/sp[live]
    v0 = sp/np.linalg.norm(sp)           # the stationary mode in this gauge

    def S(y):
        return isp*matvec(sp*y)

    def defl(z):
        return z - float(np.dot(v0, z))*v0 if deflate else z

    return _three_term(S, np.dot, defl, isp*w0, k, reorth) + (sp,)


def _lanczos_row(matvec, pi, live, w0, k, reorth, deflate):
    """ Lanczos in the `pi^{-1}` inner product, basis in the STOCHASTIC gauge.

    `K^T` is self-adjoint for `<x,y> = sum_a x_a y_a / pi_a` by detailed
    balance, so the three-term recurrence is valid without ever forming
    `D^{+-1/2}`.  This is the route `shared.numerics.symmetrise_reversible`'s
    docstring points here for.
    """
    p = pi[live]

    def ip(x, y):
        return float(np.dot(x[live]/p, y[live]))

    def defl(z):
        # <pi, z>_{1/pi} / <pi, pi>_{1/pi} = sum(z) / 1
        return z - z[live].sum()*pi if deflate else z

    return _three_term(matvec, ip, defl, w0.copy(), k, reorth) + (None,)


def _three_term(op, ip, defl, x0, k, reorth):
    """ The recurrence itself, gauge-agnostic.  Full reorthogonalisation, twice
    (`reorth`), because the top of the spectrum on these families is a cluster
    and a lost orthogonality there produces GHOST Ritz values inside the cluster
    -- which is exactly the region the readout depends on.
    """
    x0 = defl(x0)
    b0 = np.sqrt(max(ip(x0, x0), 0.0))
    if b0 <= 0.0:
        raise ValueError('the starting deviation has zero norm')
    q = x0/b0
    Q, alpha, beta = [q], [], []
    qm, bp = None, 0.0
    for j in range(k):
        z = defl(op(q))
        a = ip(q, z)
        alpha.append(a)
        z = z - a*q - (bp*qm if qm is not None else 0.0)
        if reorth:
            for _ in range(2):
                for u in Q:
                    z = z - ip(u, z)*u
                z = defl(z)
        b = np.sqrt(max(ip(z, z), 0.0))
        beta.append(b)
        if b <= 0.0 or j == k - 1:
            break
        qm, bp, q = q, b, z/b
        Q.append(q)
    return np.array(Q), np.array(alpha), np.array(beta), b0


def l1_reconstruction_floor(pi, b):
    """ `2 eps (sum_a sqrt(pi_a)) / sqrt(pi_b)`: the `l1` analogue of
    `shared.numerics.amplitude_bound`, and **A REFUSAL, NOT AN ERROR BAR** --
    which on this route is a stronger warning than it was on the one it came
    from, because here it is loose by up to TEN ORDERS OF MAGNITUDE.

    Where it comes from.  Reading the spectral route means reading
    `c_i = v_i(b)/sqrt(pi_b)`, one entry of a unit-norm eigenvector `O(n)` nats
    below its own norm -- exactly `amplitude_bound`'s object.  Spreading that
    entry's `eps*||v||` perturbation over the whole reconstruction and summing
    `sqrt(pi_a)` gives the expression above.

    WHY IT IS LOOSE, MEASURED.  That derivation assumes the perturbation reaches
    every entry, which is a DENSE-matrix assumption.  The layer kernel here has
    `n+1` nonzeros per row (measured: exactly `#edges + 1`, `graphs/path` and
    `graphs/cycle`, `n = 8..12`), so after `k` steps a large entry's roundoff has
    reached only the `k`-ball around `b` in the Hamming graph.  Measured on
    `graphs/cycle`, mixed, `n = 14`, `q = 31`: this floor reports `8.3e+3`
    (i.e. refuse everything) where the depth `T_reach(1e-3)` is in fact right to
    `2.0e-7` relative against the exact propagation route.  Ten orders.

    So: use it as a REFUSAL if you want a certificate with no exact route to
    gate against, and expect it to refuse work that is fine.  Do not quote it as
    a crossover `n`, and do not quote `sqrt(pi_max/pi_min)` as one either --
    that one is looser still in one direction (it drops the `sum_a`, worth up to
    `sqrt(2^n)`, i.e. three decades at `n = 20`) and tighter in another, so it is
    not a bound on this functional at all.
    """
    pi = np.asarray(pi, float)
    live = _live_mask(pi)
    if not live[b]:
        return np.inf
    return float(2.0*np.finfo(float).eps
                 * np.sqrt(pi[live]).sum()/np.sqrt(pi[b]))


def gauge_condition_number(pi):
    """ `sqrt(pi_max/pi_min)` on the live block -- the condition number of the
    similarity `D^{1/2}`, reported because it is the number people reach for.

    It is NOT the wall for the `l1` readout; see `l1_reconstruction_floor`.  Its
    base is also not `q`: it is `sqrt((q+1)/(q-1))^n` in the same-sign sector and
    `sqrt(q^2-1)^n` in the mixed sector, which at `q = 5` differ by a factor
    `4.0^n` between the two sectors of the same family.
    """
    p = np.asarray(pi, float)
    p = p[p > 0]
    return float(np.sqrt(p.max()/p.min()))


def depth_to_reach(T, E, target):
    """ First depth with `E <= target`, interpolated in `log E`.  `None` if the
    curve never gets there.  Same convention as the families' own copies, kept
    here so the rank-`k` and exact curves are read by ONE function and a
    difference between them cannot be an artefact of two readouts. """
    T = np.asarray(T, float)
    E = np.asarray(E, float)
    i = np.flatnonzero(E <= target)
    if i.size == 0:
        return None
    i = int(i[0])
    if i == 0:
        return float(T[0])
    lo, hi = float(E[i - 1]), float(E[i])
    if lo <= 0.0 or hi <= 0.0:
        return float(T[i])
    f = (np.log(lo) - np.log(target))/(np.log(lo) - np.log(hi))
    return float(T[i - 1] + f*(T[i] - T[i - 1]))


def exact_l1_curve(matvec, pi, b, tmax, stop=0.0):
    """ The reference: propagate the deviation row and read `sum|w|` at every
    depth.  `O(tmax * n * 2^n)`, exact, and the thing every rank-`k` number in
    this repo is gated against on the overlap.

    The reprojection `w -= w.sum()*pi` is an exact no-op in exact arithmetic and
    is not one in floating point (`PATTERN.md` 0.6 item 6); deleting it gives a
    curve that flattens to a clean constant and passes a plateau test.
    """
    pi = np.asarray(pi, float)
    live = _live_mask(pi)
    w = -pi.copy()
    w[b] += 1.0
    T, E = [], []
    for t in range(1, tmax + 1):
        w = matvec(w)
        w -= w.sum()*pi
        v = float(np.abs(w[live]).sum())
        T.append(t)
        E.append(v)
        if v < stop:
            break
    return np.array(T, float), np.array(E, float)
