#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`additive_strong` / `measurable_strong` for `perfect_matching`, deep in `eps`
and at `q = 2, 3, 5`, against a depth row with NO FITTED CONSTANT.

    python -m families.perfect_matching.addstrong_deep gate
    python -m families.perfect_matching.addstrong_deep sweep2   (or 3, or 5)

WHAT IS NEW HERE AND WHAT IS NOT.  The chain is not new: it is
`mixed_chain.marked_layer_matrix`, the same exact `2n`-state `(k, s)` chain
that `mixed_chain.stage_additive_strong` propagates, at the same label (the
weight-one mixed Pauli) and under the same label claim.  Two things are new.

**The gauge.**  `stage_additive_strong` propagates the MASS `P` and subtracts
`Pi` at the readout, so its accuracy is ABSOLUTE and it carries a measured
round-off floor -- `2.4e-12` at `n = 4096`, which is what stops its targets at
`eps = 1e-9`.  This module propagates the DEVIATION `d = P - Pi` with a
per-step mass projection `d -= sum(d)*Pi` and a `1e-100` rescaling, so its
accuracy is RELATIVE: a crossing at `eps = 1e-30` costs exactly what a
crossing at `eps = 1e-2` costs.  `PATTERN.md` 0.6 item 6 is the general
statement of why (the un-projected stationary component is multiplied by
`lambda = 1` every step and never decays); the rescaling is the same device
`mixed_chain.diagonal_curve` already uses.

**The row.**  `eq:zero` of `theory/epsilon_scaling.tex`, implicit in `T`:

    eps = 2a(q) tau_1 Lam(q^2(1 - 1/n)) sqrt(n/(2 pi (q^2-1))) lam_*(n,q)^T
    tau_1 = T - S(q) ln n,   S = (alpha + 1/2)/ln(1/lam_inf)
    a     = C_kappa (q^2-1)^{-alpha-1} ln(2q^2/(q^2+1)) / Gamma(alpha)

Nothing in it is fitted.  It SUPERSEDES `eq:current` -- the row
`figures/pm_series.addstrong_depth_form` implements -- which carries a fitted
amplitude inside its `O(1)` remainder and an explicit `-corr/n` term.  **The
`-corr/n` term must NOT be added on top of this one**: the exact `Lam` at
`q^2(1 - 1/n)` already contains it (Theo, T23 verification).

THE UNIT, SAID AT EVERY RECORD RATHER THAN IMPLIED.  `prop:add` of
`theory/convergence_notions.tex` settles it: the additive error is
`2 max_b TVD`, which is the diamond-norm distance.  What this module reads is

    eps_a(T) = sum_C |P_T[C] - Pi[C]| = 2 sum_C (P_T - Pi)^+ = 2 TVD,

the two forms being equal because the mass projection makes `sum_C d = 0`
EXACTLY rather than approximately -- and that is asserted per depth, not
assumed.  Every row this module writes carries BOTH unit fields: `unit` for
the unit of `value` (`layers` on a depth-to-reach row) and `eps_unit` for the
unit the TARGET is expressed in (the notion).  One field is not enough on a
depth row, and it is the target's unit that was wrong on the same-sign side --
see `ladder.py`, where the same correction had to be made.

`PATTERN.md` SECTION C 2.3b (`C/A`) DOES NOT APPLY HERE, and saying so is
better than silently omitting it.  That step asks every additive number to
carry `C/A`, the conditioning of a RANK-`r` TRUNCATION of the deviation
vector.  This route performs no truncation: it propagates the exact `2n`-state
chain, and its readout is the notion itself.  There is no `r`, no discarded
mode, and therefore no `C`.  What replaces it as the conditioning statement is
the pair `plateau_ratio` (the curve has not floored) and `control_noise` (an
injected relative perturbation moves a crossing by `O(eta)` and does not
amplify with `n`), both recorded per row / per stage.  The `C/A` question is
live for a rank-`r` ESTIMATE of this notion and this module does not make one.

WHAT THIS ROUTE IS AND IS NOT, unchanged from `stage_additive_strong` and
restated because a deeper `eps` does not widen a label claim: the route
propagates ONE label.  It equals `additive_strong` only inside the label
claim's verified range (`q = 2`, `n in {4,6,8,14}`, `T = 1..12`, gated by
`mixed_chain.assert_additive_label_claim`) and is a LOWER BOUND outside it.
**At `q = 3` and `q = 5` the label claim has NO verified range at all** -- the
`2^n` route never recorded those `q` -- so every `q != 2` row here is recorded
as a lower bound, `status='[V] lower bound'`, and must not be quoted as the
notion.  That is a real gap, not a formality; see `docs/working_notes.md`.
"""

import json
import sys
import time
from math import erf, exp, lgamma, log, log10, pi, sqrt
from pathlib import Path

import numpy as np

from . import cap
from . import crosssector as XS
from . import ensemble as E
from . import mixed_chain as MC
from .ladder import lam_star, log_Lam as log_Lam_interior

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'addstrong_deep.json'
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/addstrong_deep.py'

#: The unit every value in this module is in.  `PATTERN.md` 0.7's own warning:
#: `Err = max_b TVD` and `eps_a = 2 max_b TVD` were the same symbol in two
#: sections of that document and the factor reached a reported number.
UNIT = 'diamond = 2*max_b TVD = additive_strong (prop:add)'

#: TWO UNIT FIELDS, NOT ONE.  On a depth-to-reach row the VALUE is layers and
#: the TARGET is the notion, so `unit` alone cannot say which it means -- and
#: the value's unit is the half nobody was ever confused about.  See
#: `ladder.LAYERS` for the same split on the same-sign side.
LAYERS = 'layers (depth)'

#: Sizes.  The row is an `n -> infinity` statement, so `32..4096` is where it
#: is meant to be scored -- but `4, 6, 8, 10, 12` are swept too, because those
#: are the sizes at which `mixed_chain.ADDSTRONG_GATE_SIZES` verifies the
#: label claim and hence the only ones where the recorded value IS the notion
#: rather than a lower bound on it.  They cost milliseconds and they are where
#: the form is WORST; recording them is `PATTERN.md` 2.2's "record the range,
#: do not pad it", read in the direction that keeps the bad end visible.
#:
#: `80` added 2026-08-31 (night): it is the TOP OF THE VERIFIED RANGE --
#: `crosssector.identified_range('additive_strong')['n_max']` -- and the grid
#: stepped `64 -> 128` over it, so the largest point this series could draw as
#: the notion rather than as a lower bound was `64`, for a grid reason.
DEEP_SIZES = (4, 6, 8, 10, 12, 14, 16, 32, 64, 80, 128, 256, 512, 1024, 2048,
              4096)

#: Targets, `1e-1 .. 1e-20`.  The deviation gauge's cost does not depend on
#: the target, so the axis is free; `1e-20` is where `tau_1` is large enough
#: that the row's `O(1/tau_1)` next-order term is below `0.02` layers.
DEEP_EPSS = tuple(10.0**-k for k in range(1, 21))

#: The `q` this module sweeps.  `q = 5` has never been persisted for this
#: family and is the sharpest available test of an arbitrary-`q` claim.
DEEP_QS = (2, 3, 5)

#: Overlap gate: the `eps` at which `mixed_chain.addstrong_curve` (the
#: ABSOLUTE-gauge route) still clears its own measured floor by
#: `mixed_chain.FLOOR_MARGIN`, so the two routes can be compared where both
#: are entitled to an answer.
OVERLAP_EPSS = tuple(10.0**-k for k in range(1, 10))
OVERLAP_SIZES = (32, 64, 128, 256, 512, 1024)

#: Headroom on the derived overlap tolerance `floor/(eps*g)` (`gate_overlap`).
#: Measured worst ratio of gap to `floor/(eps*g)` on the current grid: 1.21.
OVERLAP_MARGIN = 3.0

#: Injected-noise probe (control A).  Relative perturbation of the initial
#: deviation; the crossing must move by `O(eta)` layers and the shift must not
#: grow with `n`.  This is measured here rather than inherited.
NOISE_ETA = 1e-10

#: Detailed balance, as in `mixed_chain`: widened to `1e-10` because the clean
#: residual of the shared `cross_pair_law` log-recursion degrades to `2.1e-12`
#: at `n = 4096`, while the corruption the guard exists to catch reads
#: `0.857`--`1.000`.
DB_TOL = MC.ADDSTRONG_DB_TOL

#: Deviation-gauge rescale threshold, as in `mixed_chain.diagonal_curve`.
RESCALE = 1e-100

#: Floor guard: `late rate / early rate` over the window past the deepest
#: crossing.  Measured clean: `1.000000` at `n = 4..10`, `1.0021` at
#: `n >= 32` (the `tau_1` prefactor, which is real and is why the tolerance is
#: not tighter).  With the mass projection off it collapses -- `control_
#: projection` measures by how much rather than asserting it can.
PLATEAU_TOL = 0.01

#: The smallest `n` at which `eq:zero`'s predicted decay rate is ASSERTED.
#: Below it the row is swept and recorded but not scored: `rate/expected` is
#: `1.95` at `n = 4`, and the row is an `n -> infinity` statement that makes no
#: claim there.  Recorded on every row as `form_scored` so a figure can render
#: the unscored sizes differently rather than a reader having to know.
FORM_MIN_N = 32


# ------------------------------------------------------- the Koenigs constants
def log_Lam_boundary(delta0, q, tol=1e-18):
    """ `log Lam(q^2 - delta0)`, `0 < delta0 < q^2 - 1`: the BOUNDARY-STABLE
    branch of the Koenigs linearizer of `F(v) = (v^2+q^2)/(q^2+1)` at `v = 1`.

    `ladder.log_Lam` deliberately refuses `v > q^2/2` -- "a ported-but-
    unexercised branch is code nobody has checked".  The mixed sector's
    extremal label sits at `v = q^2(1 - 1/n)`, i.e. `delta0 = q^2/n`, which is
    exactly the repelling fixed point's neighbourhood, so the branch is now
    exercised and is ported WITH the gate that checks it: `gate_koenigs`
    compares it against `ladder.log_Lam` on `1 < v < q^2/2`, where both are
    defined, at `q = 2, 3, 5`.

    Two phases, and the split is what makes it stable.  While `x = q^2-1-delta`
    is still `O(1)` the iteration is carried on `delta` (subtracting two nearly
    equal numbers is what the naive form does and what loses the digits); once
    `x` is small it is carried on `x` itself with `log1p`.
    """
    Q = q*q + 1.0
    d = float(delta0)
    if not 0.0 < d < q*q - 1.0:
        raise ValueError(f'delta0={d} outside (0, q^2-1) for q={q}; the '
                         f'interior branch is ladder.log_Lam')
    s = 0.0
    while q*q - 1.0 - d > 0.5:
        s += log(0.5*(Q - d))
        d = d*(2.0*q*q - d)/Q
    x = q*q - 1.0 - d
    while x > tol:
        s += log(1.0 + 0.5*x)
        x = x*(x + 2.0)/Q
    return log(q*q - 1.0) + log(1.0 - delta0/(q*q - 1.0)) + s


def constants(q):
    """ `{lam_inf, m, alpha, C_kappa, a, S}` -- every constant in `eq:zero`.

    `alpha = ln(1/lam_inf)/ln(m)` with `m = 2q^2/(q^2+1)` the multiplier at the
    REPELLING fixed point `v = q^2`; `C_kappa = lim_{d->0} Lam(q^2-d) d^alpha`
    is the boundary amplitude of the linearizer, evaluated at `d = 1e-60`
    (the limit converges as a power, so any `d` far below the smallest
    `q^2/n` in the sweep gives the same float); and
    `a = C_kappa (q^2-1)^{-alpha-1} ln(m)/Gamma(alpha)` is `prop:resonance`'s
    branching slope.  **`2a` is the slope the measurement returns**, because
    the notion is `2 TVD` while `a` is normalised on the TVD.
    """
    lam_inf = 2.0/(q*q + 1.0)
    m = 2.0*q*q/(q*q + 1.0)
    alpha = log(1.0/lam_inf)/log(m)
    d = 1e-60
    C = exp(log_Lam_boundary(d, q) + alpha*log(d))
    a = C*(q*q - 1.0)**(-alpha - 1.0)*log(m)/exp(lgamma(alpha))
    return dict(lam_inf=lam_inf, m=m, alpha=alpha, C_kappa=C, a=a,
                two_a=2.0*a, S=(alpha + 0.5)/log(1.0/lam_inf))


def log_amp_half(n, q):
    """ `log[ Lam(q^2(1-1/n)) sqrt(n/(2 pi (q^2-1))) ]`.

    The `sqrt(A/2pi)` of `PATTERN.md` 0.7 with `A = Lam^2 n/(q^2-1)`, i.e. the
    TVD-normalised amplitude.  The notion's factor `2` is NOT in here; it is
    carried by `2a` in `zero_form_eps`, exactly once, where it is visible.
    """
    return log_Lam_boundary(q*q/float(n), q) \
        + 0.5*log(n/(2.0*pi*(q*q - 1.0)))


def zero_form_eps(n, T, q=2, c=None):
    """ `eps_a` predicted at depth `T` by `eq:zero`.  NOTHING IS FITTED.

    Returns `None` where `tau_1 = T - S ln n <= 0`: the row is an asymptotic
    statement on the divergent branch and has no content at depths below the
    `S ln n` offset.  Returning `None` rather than a negative `eps` is the
    point -- a form that silently changes sign is the kind of thing that ends
    up plotted.
    """
    c = constants(q) if c is None else c
    tau1 = T - c['S']*log(n)
    if tau1 <= 0.0:
        return None
    return c['two_a']*tau1*exp(log_amp_half(n, q))*lam_star(n, q)**T


def zero_form_depth(n, eps, q=2, c=None, tol=1e-12, itmax=200):
    """ `T` solving `zero_form_eps(n, T, q) = eps` -- the row as a depth.

    The equation is `ln eps = ln(2a) + ln tau_1 + log_amp + T ln lam_*`, which
    is monotone decreasing in `T` for `tau_1 > 0` once `T` is past the small
    window where `ln tau_1` still grows faster than `T ln lam_*` shrinks.  The
    fixed point below is written on `tau_1` and converges in a handful of
    steps from the `ln tau_1 = 0` start; a bisection fallback covers the case
    where it does not, so this never returns an unconverged number.

    NEVER add `eq:current`'s `-(q^2+1)/(2(q^2-1) ln m)/n` on top of this.  The
    exact `Lam(q^2(1-1/n))` already contains that correction; adding it applies
    the same finite-`n` term twice.
    """
    c = constants(q) if c is None else c
    g = log(1.0/lam_star(n, q))
    base = log(c['two_a']) + log_amp_half(n, q) - log(eps)
    off = c['S']*log(n)
    # T = (base + ln tau_1)/g, tau_1 = T - off.  Iterate on tau_1.
    tau = max((base - off*g)/g, 1e-3)
    for _ in range(itmax):
        T = (base + log(tau))/g
        new = T - off
        if new <= 0.0:
            return None
        if abs(new - tau) < tol*max(1.0, tau):
            return T
        tau = new
    lo, hi = 1e-12, 1e6                      # bisection fallback on tau_1
    for _ in range(400):
        mid = 0.5*(lo + hi)
        if (base + log(mid))/g - off > mid:
            lo = mid
        else:
            hi = mid
    T = (base + log(0.5*(lo + hi)))/g
    return T if T - off > 0.0 else None


# ------------------------------------------------------ the deviation-gauge run
def deep_curve(n, q=2, smax=None, epss=DEEP_EPSS, transpose=False,
               noise=0.0, seed=0, project=True):
    """ `log10 eps_a(T)`, `T = 1..smax`, in the DEVIATION gauge.

    `eps_a(T) = sum_C |P_T - Pi|`, which is `2 TVD` -- the notion, not the TVD.
    The two are equal here because the mass projection makes `sum_C d` exactly
    zero, and that is checked per depth rather than assumed: `mass_residual`
    on the returned dict is the worst `|sum d| / sum|d|` over the run, and a
    value above `1e-12` means the readout is no longer `2 TVD` and the row is
    not the notion.

    `noise` injects a relative perturbation of that size into the initial
    deviation (control A), `transpose` propagates `d @ M.T` (control B),
    `project=False` drops the per-step mass projection (control C).  All three
    exist so the guards are DEMONSTRATED firing rather than asserted capable.
    `project=False` is `PATTERN.md` 0.6 item 6's named failure mode: the
    stationary component roundoff injects is multiplied by `lambda = 1` every
    step and never decays, so the curve flattens smoothly onto a clean
    constant.  That is what `plateau_ratio` is the guard against.

    Returns `y` in `log10`, never in linear `eps`: at `n = 4096` and
    `smax = 130` the deviation passes `10^-40` and keeps going, and the whole
    point of the gauge is that the small end is as accurate as the large one.
    """
    smax = deep_smax(n, q, epss) if smax is None else smax
    M = MC.marked_layer_matrix(n, q)
    Pi, _ = MC.marked_reference(n, q)
    MC.assert_marked_reference(n, q, Pi)
    db = MC.assert_detailed_balance(M[1:, 1:], Pi[1:], tol=DB_TOL,
                                    what=f'mixed marked chain q={q}')
    A = M.T if transpose else M
    i11 = MC.marked_states(n).index((1, 1))
    d = -Pi.copy()
    d[i11] += 1.0
    if noise:
        rng = np.random.default_rng(seed)
        d = d*(1.0 + noise*rng.standard_normal(d.shape))
    y = np.empty(smax)
    shift, mass = 0.0, 0.0
    for s in range(smax):
        d = d @ A
        if project:
            d -= d.sum()*Pi                 # PATTERN.md 0.6 item 6
        tot = float(np.abs(d).sum())
        if tot == 0.0:
            raise AssertionError(f'n={n} q={q}: the deviation collapsed to '
                                 f'exactly zero at T={s+1}')
        mass = max(mass, abs(float(d.sum()))/tot)
        mx = float(np.abs(d).max())
        if 0.0 < mx < RESCALE:
            d /= RESCALE
            shift += log10(RESCALE)
        y[s] = log10(tot) + shift
    return dict(n=n, q=q, smax=smax, y=y, mass_residual=mass,
                detailed_balance=db,
                positive_part_gap=_positive_part_gap(n, q, A, Pi, i11))


def _positive_part_gap(n, q, A, Pi, i11, depth=8):
    """ `max_T | sum|d| - 2 sum d^+ | / sum|d|` over the first few depths.

    The identity `2 TVD = sum|d|` holds iff `sum d = 0`.  `mass_residual`
    already watches `sum d`; this watches the CONSEQUENCE directly, on the
    readout itself, because `PATTERN.md` 0.6's standing complaint is checks
    that verify a necessary condition and are named for the sufficient one.
    """
    d = -Pi.copy()
    d[i11] += 1.0
    worst = 0.0
    for _ in range(depth):
        d = d @ A
        d -= d.sum()*Pi
        tot = float(np.abs(d).sum())
        if tot > 0.0:
            worst = max(worst, abs(tot - 2.0*float(np.maximum(d, 0.0).sum()))
                        / tot)
    return worst


def deep_smax(n, q, epss=DEEP_EPSS):
    """ Depths to propagate: past the deepest target, with margin.

    `S ln n` is the offset the row itself carries and
    `ln(1/eps_min)/ln(1/lam_*)` is the decay; `+ 12/ln(1/lam_*) + 10` is the
    margin, which exists so the LOCAL-RATE check below has a window past the
    last crossing rather than ending on it.
    """
    c = constants(q)
    g = log(1.0/lam_star(n, q))
    return int(c['S']*log(n) + (log(1.0/min(epss)) + 12.0)/g) + 10


def deep_crossing(y, eps):
    """ Depth at which the `log10` curve reaches `eps`.  Delegates to
    `mixed_chain.crossing_log10` so the two stages cannot drift apart in what
    a crossing means. """
    return MC.crossing_log10(y, eps)


def local_rate(y, lo, hi):
    """ `-(y[hi] - y[lo])/(hi - lo) * ln10`, the measured decay per layer over
    a window, in the same units as `ln(1/lam_*)`.

    THIS IS THE FLOOR GUARD IN THIS GAUGE, and it replaces rather than
    supplements the absolute-floor guard of `mixed_chain.addstrong_curve`.
    An absolute floor is what the mass gauge has; the deviation gauge has a
    RELATIVE one, so a floor cannot be read off the value of the curve.  What
    round-off does here instead is flatten the local rate -- and
    `PATTERN.md` 0.6 item 6 is explicit that plateau, not level, is the
    primary symptom.
    """
    return -(y[hi] - y[lo])/(hi - lo)*log(10.0)


def plateau_ratio(y, lo, hi):
    """ `rate(mid..hi) / rate(lo..mid)` -- THE FLOOR GUARD, and it is
    independent of any model.

    A curve that has floored stops decaying, so its LATE rate collapses toward
    zero while its early rate does not; the ratio is the plateau test
    `PATTERN.md` 0.6 item 6 asks for, in the form that does not need to know
    what the rate should be.

    **This is deliberately separate from `expected_rate`.**  An earlier version
    of this module used `rate/ln(1/lam_*)` as the floor guard, and at `n = 4`
    that reads `1.95` and raised -- with a message saying the curve had
    floored, which is FALSE: `n = 4` decays perfectly cleanly, at a rate the
    asymptotic row simply does not predict.  A check whose failure branch names
    the wrong cause is worse than no check (`PATTERN.md` 0.7), so the two
    questions are now two functions: *has it floored* (this one, asserted
    everywhere) and *does it decay at the rate the row predicts* (that one,
    recorded everywhere and asserted only where the row claims to hold).

    Measured on the clean curve: `1.000000` at `n = 4..10`, `1.0021` at
    `n = 32..4096` (the `tau_1` prefactor, which is real).  Measured with the
    mass projection switched off (`deep_curve(project=False)`, control C):
    it collapses.
    """
    mid = (lo + hi)//2
    early = local_rate(y, lo, mid)
    late = local_rate(y, mid, hi)
    return late/early if early else float('inf')


def expected_rate(n, q, lo, hi, c=None):
    """ What `local_rate` must return if the curve has not floored.

    **NOT `ln(1/lam_*)`, and getting that wrong makes a sharp check blunt.**
    The row is `eps_a = 2a tau_1 A lam_*^T`, so the curve carries a factor
    LINEAR in `tau_1 = T - S ln n` on top of the exponential and its log-slope
    is `ln lam_* + 1/tau_1`.  Integrating that over the window,

        expected  =  ln(1/lam_*)  -  ln(tau_1(hi)/tau_1(lo)) / (hi - lo)

    At `q = 2, n = 4096` this is `1.7%` below `ln(1/lam_*)`, which is exactly
    the size of the deviation a first version of this guard tolerated at
    `2%` -- a guard whose slack is the same size as a term it left out is one
    coincidence away from being no guard.  With the `tau_1` term in, the
    measured ratio comes in at `1.000` to `2e-3` and the tolerance is `0.5%`.
    """
    c = constants(q) if c is None else c
    g = log(1.0/lam_star(n, q))
    off = c['S']*log(n)
    t_lo, t_hi = (lo + 1) - off, (hi + 1) - off   # y is indexed T = 1..
    if t_lo <= 0.0 or t_hi <= 0.0:
        return g
    return g - log(t_hi/t_lo)/(hi - lo)


# ------------------------------------------------------------------- the gates
def gate_koenigs(qs=DEEP_QS, tol=1e-13):
    """ GATE 0: the ported boundary branch against the family's own interior
    branch, on the overlap `1 < v < q^2/2` where both are defined.

    `ladder.log_Lam` has been in this family since the same-sign ladder and is
    gated there against the upstream ablation; `log_Lam_boundary` is new code
    for a region that one refuses.  Comparing them where they overlap is the
    only check available that does not re-derive the linearizer.
    """
    worst, where = 0.0, None
    for q in qs:
        for v in (1.05, 1.2, 1.5, 1.9, min(1.99, 0.499*q*q)):
            if not 1.0 < v < 0.5*q*q:
                continue
            a = log_Lam_interior(v, q)
            b = log_Lam_boundary(q*q - v, q)
            if abs(a - b) > worst:
                worst, where = abs(a - b), (q, v)
    if worst > tol:
        raise AssertionError(
            f'the ported boundary branch disagrees with ladder.log_Lam by '
            f'{worst:.2e} at q={where[0]}, v={where[1]}. These are two '
            f'implementations of one function; a disagreement is a port bug, '
            f'not a tolerance.')
    return worst, where


def gate_biglog10(tol=2e-15):
    """ GATE 0b: `mixed_chain._big_log10`'s two branches agree.

    The binary branch exists because `q = 5, n = 4096` makes `q^{2n}-1` longer
    than CPython will stringify.  It is a fallback, so it never runs where the
    decimal branch does -- which means nothing else in the repo compares them.
    """
    worst = 0.0
    for e in (10, 100, 1000, 4000):
        x = 5**e + 7
        b = x.bit_length() - 1
        binary = b*log10(2.0) + log10(x/(1 << b))
        worst = max(worst, abs(binary - MC._big_log10(x))/abs(binary))
    if worst > tol:
        raise AssertionError(f'_big_log10 branches disagree by {worst:.2e} '
                             f'relative')
    return worst


def gate_overlap(ns=OVERLAP_SIZES, q=2, epss=OVERLAP_EPSS):
    """ GATE 1, AND IT IS THE ONE THAT MATTERS: the deviation gauge against
    `mixed_chain.addstrong_curve`, the family's existing absolute-gauge
    `additive_strong` stage, on the overlap of `n` and `eps` where both routes
    are entitled to an answer.

    **The tolerance is the OLD route's floor, not a constant, and it is
    DERIVED rather than chosen.**  The mass gauge's curve is known to an
    absolute `floor`, so at a target `eps` its log10 ordinate is uncertain by
    `floor/(eps ln10)` decades; the curve falls at `log10(1/lam_*) = g/ln10`
    decades per layer, so the crossing is uncertain by

        dT  =  floor / (eps * g),      g = ln(1/lam_*(n,q))

    layers.  A fixed tolerance would either pass everything at large `eps` or
    fail everything at small `eps`; this one scales with both the floor and
    the target, which is what makes each cell a real comparison.  `OVERLAP_
    MARGIN` of headroom sits on top and the measured ratio is recorded per
    cell, so a reader sees how tight it is rather than that it passed.

    *An earlier version of this gate used `3*(floor/eps)/ln10`, which is the
    same quantity with `g` replaced by `1`.  At `q = 2` that is a factor
    `1/g = 1.12` -- it FAILED at `n = 128, eps = 1e-9` by 3%, which is a
    tolerance that was never derived rather than a disagreement.*

    The direction of the check matters too: **the old route is the limited
    one**.  Where they disagree it is not evidence against the new gauge; the
    disagreement TRACKING `floor/eps` decade by decade is the evidence that it
    is the old route's floor and not a discrepancy.
    """
    out = []
    for n in ns:
        cur = MC.addstrong_curve(n, q)
        yr = np.log10(np.maximum(cur['y'], 1e-300))
        yn = deep_curve(n, q, smax=cur['smax'], epss=(min(epss),))['y']
        floor, g = cur['floor'], log(1.0/lam_star(n, q))
        for eps in epss:
            tr, tn = deep_crossing(yr, eps), deep_crossing(yn, eps)
            if tr is None or tn is None:
                continue
            dT = floor/(eps*g)
            out.append(dict(n=n, eps=eps, raw=tr, dev=tn, gap=abs(tr - tn),
                            floor=floor, dT=dT,
                            bound=max(OVERLAP_MARGIN*dT, 1e-9)))
    if not out:
        raise AssertionError('the overlap gate produced no cells; it cannot '
                             'fire and must not be reported as passed')
    bad = [r for r in out if r['gap'] > r['bound']]
    if bad:
        r = max(bad, key=lambda r: r['gap']/r['bound'])
        raise AssertionError(
            f"the two gauges disagree at n={r['n']}, eps={r['eps']:g} by "
            f"{r['gap']:.3e} layers against the mass gauge's own floor bound "
            f"{r['bound']:.3e}. Both routes read the same chain at the same "
            f"label; this is a gauge bug, not a precision question.")
    return out


def gate_recorded(q=2, tol=1e-11):
    """ GATE 2: the deviation curve against every `additive_strong` value in
    `reference/all_notions.json`, which the full `2^n` route computed by a
    different construction entirely (`dense_2n` / `dense_2n_recursive`).

    This is the only gate here whose reference was produced without the
    lumped chain, so it is the one that would catch a class multiplicity in
    the reduction.  It runs at `n = 4, 6, 8, 14` -- the sizes the `2^n` route
    reached -- and `n = 2` is checked as an exact zero instead, per
    `mixed_chain`'s note.
    """
    p = HERE/'reference'/'all_notions.json'
    rows = [r for r in json.loads(p.read_text())['sweep']
            if r['notion'] == 'additive_strong' and r['q'] == q
            and r['n'] in MC.ADDSTRONG_GATE_SIZES and r['T'] is not None]
    if not rows:
        raise AssertionError('no recorded additive_strong rows to gate on')
    curves = {}
    worst, where = 0.0, None
    for r in sorted(rows, key=lambda r: (r['n'], r['T'])):
        n, T = r['n'], r['T']
        if n not in curves:
            curves[n] = deep_curve(n, q, smax=max(x['T'] for x in rows))['y']
        got = 10.0**curves[n][T - 1]
        rel = abs(got - r['value'])/abs(r['value']) if r['value'] else abs(got)
        if rel > worst:
            worst, where = rel, (n, T)
    if worst > tol:
        raise AssertionError(
            f'the deviation gauge disagrees with the 2^n route at '
            f'n={where[0]}, T={where[1]} by {worst:.3e} relative. That route '
            f'shares no code with this one; a disagreement is a wrong number '
            f'somewhere, not a gauge.')
    return worst, where, len(rows)


def gate_mpmath(n=32, q=2, dps=50, smax=72, epss=(1e-2, 1e-6, 1e-12, 1e-18)):
    """ GATE 3: the SAME float64 matrix propagated at `dps=50`.

    What this does and does not certify.  It certifies that the float64
    PROPAGATION of `marked_layer_matrix` is not what limits the deep
    crossings -- it takes the matrix as given and asks only whether the
    arithmetic on it holds up to `eps = 1e-18`.  It does NOT certify the
    matrix, which is gate 1's and gate 2's job.  Saying which is which is the
    point: an extended-precision run of a wrong matrix agrees with itself
    perfectly.
    """
    from mpmath import mp, mpf
    mp.dps = dps
    Mf = MC.marked_layer_matrix(n, q)
    Pi, _ = MC.marked_reference(n, q)
    i11 = MC.marked_states(n).index((1, 1))
    M = [[mpf(x) for x in row] for row in Mf]
    Pim = [mpf(x) for x in Pi]
    d = [mpf(-x) for x in Pi]
    d[i11] += 1
    K = len(d)
    y = []
    for _ in range(smax):
        nd = [sum(d[i]*M[i][j] for i in range(K)) for j in range(K)]
        tot = sum(nd)
        d = [nd[j] - tot*Pim[j] for j in range(K)]
        y.append(float(mp.log(sum(abs(x) for x in d), 10)))
    yf = deep_curve(n, q, smax=smax)['y']
    worst = 0.0
    for eps in epss:
        a, b = deep_crossing(np.array(y), eps), deep_crossing(yf, eps)
        if a is None or b is None:
            raise AssertionError(f'no crossing at eps={eps:g} within '
                                 f'smax={smax}; the gate cannot fire')
        worst = max(worst, abs(a - b))
    if worst > 1e-8:
        raise AssertionError(
            f'float64 and dps={dps} disagree by {worst:.2e} layers over '
            f'eps={epss}. The deviation gauge is claimed to be relative-'
            f'accurate; this is the measurement of that claim and it failed.')
    return worst


def control_noise(ns=(64, 256, 1024), q=2, eta=NOISE_ETA,
                  epss=(1e-2, 1e-10, 1e-18)):
    """ CONTROL A: inject a relative perturbation `eta` into the initial
    deviation and measure how far the crossings move.

    THE CLAIM BEING TESTED IS "NO AMPLIFICATION WITH `n`", and it is measured
    here rather than inherited.  A relative perturbation of the amplitude
    shifts a crossing by `eta/ln(10) ` decades, i.e. `~eta/ln(1/lam_*)`
    layers, INDEPENDENTLY of the target -- so the shift should be flat in
    `eps` and flat in `n`.  A shift that grew with `n` would say the gauge is
    amplifying round-off and every deep crossing here would be worth nothing.
    """
    out = []
    for n in ns:
        clean = deep_curve(n, q)['y']
        dirty = deep_curve(n, q, noise=eta)['y']
        shifts = []
        for eps in epss:
            a, b = deep_crossing(clean, eps), deep_crossing(dirty, eps)
            if a is not None and b is not None:
                shifts.append(abs(a - b))
        out.append(dict(n=n, eta=eta, worst=max(shifts), shifts=shifts))
    grow = out[-1]['worst']/max(out[0]['worst'], 1e-300)
    if out[-1]['worst'] > 1e3*eta:
        raise AssertionError(
            f'injecting {eta:g} relative noise moved a crossing by '
            f"{out[-1]['worst']:.2e} layers at n={out[-1]['n']}. The gauge is "
            f'amplifying; the deep crossings are not usable.')
    return out, grow


def control_projection(ns=(64, 1024), q=2, eps=1e-20):
    """ CONTROL C: the per-step mass projection switched off.

    `PATTERN.md` 0.6 item 6 is explicit that this is the failure mode whose
    symptom is a CLEAN plateau rather than noise, and that the plateau test is
    therefore primary.  Measured here: without the projection the curve stops
    at `~1e-15` and never reaches `1e-20` at any `n`, `mass_residual` goes to
    exactly `1.0` (the entire surviving deviation IS the stationary mode), and
    the plateau ratio over the tail collapses.

    Both guards fire, and that is worth having rather than one: the mass
    residual fires at the first depth and the plateau fires at the readout, so
    a future change that keeps the projection but loses the rescaling would
    still be caught by the second.
    """
    out = []
    for n in ns:
        bad = deep_curve(n, q, project=False)
        y = bad['y']
        if deep_crossing(y, eps) is not None:
            raise AssertionError(
                f'n={n}: the UNPROJECTED run reached eps={eps:g}. It is not '
                f'supposed to be able to -- the un-projected stationary mode '
                f'floors it near 1e-15 -- so this control no longer '
                f'demonstrates anything.')
        lo = len(y)//2
        pl = plateau_ratio(y, lo, len(y) - 1)
        if abs(pl - 1.0) <= PLATEAU_TOL:
            raise AssertionError(
                f'n={n}: the unprojected curve\'s plateau ratio is {pl:.6f}, '
                f'inside the {PLATEAU_TOL} band the sweep asserts. The floor '
                f'guard would PASS a floored curve and has not been shown to '
                f'be a guard.')
        out.append(dict(n=n, floor_log10=float(y[-1]),
                        mass_residual=bad['mass_residual'], plateau=pl))
    return out


def control_transpose(n=128, q=2, epss=(1e-2, 1e-9)):
    """ CONTROL B: `d @ M.T`.  `PATTERN.md` 0.6 item 1 -- the transpose
    propagates columns, which are not probability vectors.

    The separation is shown against a WRITTEN number, not against the
    curve's own guards: at `n = 8, T = 1` the recorded `additive_strong` is
    `1.9973449301899757` and the transposed run must miss it grossly.  The
    `n = 128` behaviour is reported beside it and is a *second, weaker* kind
    of evidence -- there the transposed curve DIVERGES (`10^0.54` at `T = 1`
    to `10^16.5` at `T = 87`), so no crossing exists and every target is
    refused for free.  Refused-for-free is a pass that shows nothing about a
    readout that happened to be sensitive; the `n = 8` comparison is the one
    that does not depend on that, which is why both are kept.
    """
    b8 = deep_curve(8, q, smax=12, transpose=True)
    v8 = MC.ADDSTRONG_QUOTED[(8, 1)]
    got8 = 10.0**b8['y'][0]
    rel8 = abs(got8 - v8)/v8
    if rel8 < 0.1:
        raise AssertionError(
            f'the transposed applier at n=8, T=1 returned {got8:.6e} against '
            f'the recorded {v8:.6e} -- {rel8:.3e} relative, so gate 2 would '
            f'pass it and this stage has NOT shown its direction is checked.')
    good = deep_curve(n, q)['y']
    bad = deep_curve(n, q, transpose=True)['y']
    diverges = (float(bad[0]), float(bad[-1]))
    if bad[-1] <= bad[0]:
        raise AssertionError(
            f'the transposed curve at n={n} still decays ({bad[0]:.3f} -> '
            f'{bad[-1]:.3f} in log10). The recorded reason it is refused is '
            f'that it diverges; if that stopped being true the refusal has a '
            f'different cause and must be remeasured, not inherited.')
    gaps = []
    for eps in epss:
        a, b = deep_crossing(good, eps), deep_crossing(bad, eps)
        gaps.append((eps, a, b, None if b is None else abs(a - b)))
    return dict(n8_value=got8, n8_recorded=v8, n8_relative=rel8, gaps=gaps,
                diverges=diverges)


# ----------------------------------------------------------------- the records
def record(rows, **kw):
    """ One row.  `sector='mixed'` is the SECTOR THE CURVE WAS PROPAGATED IN
    and is not a claim about the notion: `additive_strong` is the max over
    BOTH sectors, and whether this mixed curve attains it is the CROSS-SECTOR
    step, which has its own range and is stamped on every row below (F55).

    `q != 2` rows get `cross_sector = 'not applicable'` rather than a range:
    the same-sign sweep is `q = 2` only, so there is nothing to compare
    against at all there -- which is a stronger statement than "unchecked at
    this n" and must not be collapsed into it.
    """
    row = dict(family='perfect_matching', notion='additive_strong',
               sector='mixed', q=None, n=None, T=None, value=None, eps=None,
               unit=LAYERS, eps_unit=UNIT,
               route='mixed_marked_chain/deep_curve',
               status='[V]', tolerance=None, cost_seconds=None,
               cross_sector=None, cross_sector_range=None,
               generated_by=GENERATED_BY, code_version=CODE_VERSION)
    row.update(kw)
    if row['cross_sector'] is None and row.get('n') is not None:
        if row.get('q') != 2:
            row['cross_sector'] = (
                f'not applicable at q={row.get("q")}: the same-sign sweep is '
                f'q=2 only, so no cross-sector comparison exists at any n')
        else:
            xs = XS.verified('additive_strong')
            top = xs['T_max_by_n'].get(row['n'])
            row['cross_sector'] = (
                f'both sectors, T<={top}' if top is not None
                else 'mixed only -- cross-sector UNCHECKED at this n')
            row['cross_sector_range'] = dict(
                sizes=xs['sizes'], mixed_only_sizes=xs['mixed_only_sizes'],
                T_max_by_n=xs['T_max_by_n'], route=xs['mixed_route'],
                same_route=xs['same_route'])
    rows.append(row)


def write(rows, stage):
    OUT.parent.mkdir(parents=True, exist_ok=True)
    blob = json.loads(OUT.read_text()) if OUT.exists() else {}
    blob[stage] = rows
    OUT.write_text(json.dumps(blob, indent=1, sort_keys=True,
                              default=float) + '\n')
    print(f'wrote {len(rows)} rows to {OUT} under stage {stage!r}')


# ------------------------------------------------------------------ the stages
def stage_gate(q=2):
    """ Every gate and both controls, with their numbers written out.

    Run this before believing any row `stage_sweep` writes.  Nothing here
    produces a deliverable; the output is the evidence that the deliverables
    are worth reading, and it is recorded as rows so a reader finds the
    numbers rather than the word "passed".
    """
    # 4 s, MEASURED (3.6 s).  The six `addstrong_curve` rebuilds of gate 1
    # are most of it; nothing here goes past n=1024.
    tok = cap.predict('addstrong_deep gates', 10.0, ns=1024)
    rows = []
    t0 = time.time()
    w, where = gate_koenigs()
    print(f'gate 0  -- ported boundary Koenigs branch vs ladder.log_Lam on '
          f'1 < v < q^2/2, q=2,3,5: worst {w:.2e} at q={where[0]}, '
          f'v={where[1]}')
    record(rows, notion='koenigs_linearizer', q=None, value=w,
           route='addstrong_deep/log_Lam_boundary vs ladder/log_Lam',
           readout='max abs difference of log Lam', unit='log Lam (unitless)',
           eps_unit=None,
           tolerance=1e-13, status='[V] gate')

    w2 = gate_biglog10()
    print(f'gate 0b -- _big_log10 decimal vs binary branch: worst {w2:.2e} '
          f'relative')
    record(rows, notion='big_log10', q=None, value=w2,
           route='mixed_chain/_big_log10', readout='max relative difference',
           unit='relative', eps_unit=None, tolerance=2e-15,
           status='[V] gate')

    over = gate_overlap(q=q)
    worst = max(r['gap'] for r in over)
    tight = max(over, key=lambda r: r['gap']/r['bound'])
    print(f"gate 1  -- vs mixed_chain.addstrong_curve (the ABSOLUTE gauge) on "
          f"{len(over)} overlap cells, n={OVERLAP_SIZES}, eps=1e-1..1e-9:")
    print(f"           worst gap {worst:.3e} layers; tightest cell n="
          f"{tight['n']}, eps={tight['eps']:g}: gap {tight['gap']:.3e} "
          f"= {tight['gap']/tight['dT']:.2f}x the mass gauge's own "
          f"floor/(eps*g) = {tight['dT']:.3e}, margin {OVERLAP_MARGIN:g}x")
    for r in over:
        record(rows, n=r['n'], q=q, value=r['gap'], eps=r['eps'],
               route='deep_curve vs mixed_chain/addstrong_curve',
               readout='overlap gap, layers', unit=LAYERS, eps_unit=UNIT,
               tolerance=r['bound'], status='[V] gate',
               note=f"raw {r['raw']:.6f}, dev {r['dev']:.6f}, mass-gauge "
                    f"floor {r['floor']:.3e}, floor/(eps*g) {r['dT']:.3e}, "
                    f"gap/that {r['gap']/r['dT']:.3f}")

    wr, wh, ncells = gate_recorded(q=q)
    print(f'gate 2  -- vs the 2^n route in reference/all_notions.json, '
          f'{ncells} cells at n={MC.ADDSTRONG_GATE_SIZES}: worst relative '
          f'{wr:.3e} at n={wh[0]}, T={wh[1]}')
    record(rows, n=wh[0], q=q, T=wh[1], value=wr,
           route='deep_curve vs all_notions.json dense_2n',
           readout='worst relative difference', unit='relative',
           eps_unit=UNIT, tolerance=1e-11, status='[V] gate',
           note=f'{ncells} cells')

    wm = gate_mpmath()
    print(f'gate 3  -- float64 vs mpmath dps=50 on the SAME matrix, n=32, '
          f'eps=1e-2..1e-18: worst {wm:.2e} layers')
    record(rows, n=32, q=q, value=wm, route='deep_curve vs mpmath dps=50',
           readout='worst crossing difference', unit=LAYERS, eps_unit=UNIT,
           tolerance=1e-8, status='[V] gate')

    noise, grow = control_noise(q=q)
    print(f'control A -- injected relative noise eta={NOISE_ETA:g}:')
    for r in noise:
        print(f"           n={r['n']:5d}  worst crossing shift "
              f"{r['worst']:.2e} layers  (per target: "
              f"{', '.join('%.1e' % s for s in r['shifts'])})")
    print(f'           growth from n={noise[0]["n"]} to n={noise[-1]["n"]}: '
          f'{grow:.2f}x -- flat means no amplification with n')
    for r in noise:
        record(rows, n=r['n'], q=q, value=r['worst'], eps=None,
               route='deep_curve, noise-injected initial deviation',
               readout='worst crossing shift, layers', unit=LAYERS,
               eps_unit=UNIT, tolerance=NOISE_ETA*1e3,
               status='[X] control, NOT a result',
               note=f'eta={r["eta"]:g}; shifts per target '
                    f'{[float("%.3e" % s) for s in r["shifts"]]}')

    proj = control_projection(q=q)
    print(f'control C -- per-step mass projection SWITCHED OFF '
          f'(PATTERN.md 0.6 item 6):')
    for r in proj:
        print(f"           n={r['n']:5d}  curve floors at 10^{r['floor_log10']:.2f}"
              f", |sum d|/sum|d| = {r['mass_residual']:.6f}, plateau ratio "
              f"{r['plateau']:.4f} -- both guards fire")
    for r in proj:
        record(rows, n=r['n'], q=q, value=r['plateau'], eps=None,
               route='deep_curve, project=False',
               readout='plateau ratio of the floored curve', unit='ratio',
               eps_unit=None, tolerance=PLATEAU_TOL,
               corruption='per-step mass projection removed',
               status='[X] deliberate corruption, recorded as a control -- '
                      'NOT a result',
               note=f"floors at 10^{r['floor_log10']:.2f}; mass residual "
                    f"{r['mass_residual']:.6f} (the whole surviving deviation "
                    f"IS the stationary mode)")

    ct = control_transpose(q=q)
    print(f'control B -- TRANSPOSED applier (d @ M.T):')
    print(f"           n=8, T=1: {ct['n8_value']:.6e} against the recorded "
          f"{ct['n8_recorded']:.6e} -- {ct['n8_relative']:.3f} relative, "
          f"gate 2 fires")
    print(f"           n=128: the transposed curve DIVERGES, log10 eps_a "
          f"{ct['diverges'][0]:.3f} -> {ct['diverges'][1]:.3f}, so it has no "
          f"crossing at all")
    for eps, a, b, gap in ct['gaps']:
        print(f'           n=128, eps={eps:g}: {b} against the correct '
              f'{a:.5f}' + ('' if gap is None else f'  ({gap:.2f} layers)'))
    record(rows, n=8, q=q, T=1, value=ct['n8_value'],
           route='deep_curve, transpose=True',
           readout='eps_a at T=1', unit=UNIT, eps_unit=None, tolerance=None,
           corruption='TRANSPOSED applier (d @ M.T)',
           status='[X] deliberate corruption, recorded as a control -- '
                  'NOT a result',
           note=f"the recorded value is {ct['n8_recorded']:.6e}; "
                f"{ct['n8_relative']:.3f} relative")
    print(f'\nall gates pass  ({time.time() - t0:.1f}s)')
    cap.check(tok)
    write(rows, 'gates')


def stage_sweep(q=2, ns=DEEP_SIZES, epss=DEEP_EPSS):
    """ **Depth-to-reach `eps` for `additive_strong` / `measurable_strong`**,
    `eps = 1e-1 .. 1e-20`, `n = 32..4096`, at one `q`, against `eq:zero`.

    THREE THINGS ARE RECORDED PER CELL and the third is the deliverable:
    the exact depth, the zero-parameter row's depth, and their difference.
    The row has no fitted constant, so the residual is the whole test -- there
    is nothing in it that could have been tuned to make it small.

    THE FLOOR GUARD, in this gauge.  There is no absolute floor to refuse
    against; what round-off does here is flatten the curve.  So every size
    asserts that the local decay rate over the window PAST the deepest
    crossing still matches `ln(1/lam_*)` to 2%.  A run that had floored would
    have a rate falling to zero there, and the crossings would be read off
    noise.  The measured rate is recorded on every row rather than the pass.

    THE LABEL CLAIM.  `q = 2` is inside the claim's verified range
    (`n in {4,6,8,14}`, `T = 1..12`) and is recorded as the notion.  **`q = 3`
    and `q = 5` are outside it entirely** -- the `2^n` route never ran there,
    so nothing has checked that the weight-one mixed Pauli is the additive
    argmax at those `q`. Those rows are LOWER BOUNDS and say so in `status`.
    """
    E.assert_series_covers_label_claim(ns, 'addstrong_deep.stage_sweep (deep additive_strong series)')
    c = constants(q)
    # 70 s, and DELIBERATELY on the high side.  MEASURED on the 14-size grid:
    # 65.2 / 25.7 / 23.6 s at q = 2 / 3 / 5 on a cold run, 16-17 s at every q
    # once the n=4096 build is warm -- a 4x spread on the same work, so
    # `cap.predict` reports a COST MODEL MISS on the warm runs and that is the
    # safe direction.  Do not lower it to the warm number: the cold number is
    # the one a fresh session pays.  q=2 is the slow q because `deep_smax`
    # scales like 1/ln(1/lam_*), 3x longer at q=2 than at q=5.
    tok = cap.predict(f'addstrong_deep sweep q={q}, {len(ns)} sizes, '
                      f'{len(epss)} targets', 70.0, ns=ns[-1])
    cap.predict_bytes(f'marked chain at n={ns[-1]}',
                      8*(2*ns[-1])**2 + 8*ns[-1]**2, ns=ns[-1])
    inside = (q == 2)
    if inside:
        claim = MC.assert_additive_label_claim()
        print(f'label claim verified at q=2, n={claim["sizes"]}, T=1..12; '
              f'exception {claim["exception"]}')
    else:
        print(f'label claim NOT VERIFIED at q={q}: the 2^n route recorded '
              f'additive_strong only at q=2, so every row below is a LOWER '
              f'BOUND on the notion, not the notion.')
    print(f'constants: alpha={c["alpha"]:.6f}  C_kappa={c["C_kappa"]:.6g}  '
          f'2a={c["two_a"]:.6f}  S={c["S"]:.6f}')
    status = '[V]' if inside else '[V] lower bound (label claim unverified '\
                                  'at this q)'
    note = ('exact 2*max_b TVD at the weight-one mixed Pauli, deviation gauge '
            'with per-step mass projection; residual is eq:zero minus exact, '
            'in layers, and eq:zero has NO fitted constant')
    rows = []
    print(f'\n{"n":>5} {"smax":>5} {"plateau":>9} {"rate/exp":>9} ' +
          ' '.join(f'{f"1e-{k}":>9}' for k in (1, 5, 10, 15, 20)) +
          f' {"resid@1e-20":>12}')
    for n in ns:
        t0 = time.time()
        cur = deep_curve(n, q, epss=epss)
        cost = round(time.time() - t0, 3)
        if cur['mass_residual'] > 1e-12:
            raise AssertionError(
                f'n={n} q={q}: |sum d|/sum|d| reached '
                f'{cur["mass_residual"]:.2e}, so sum|d| is no longer 2*TVD '
                f'and the readout is not the notion.')
        if cur['positive_part_gap'] > 1e-12:
            raise AssertionError(
                f'n={n} q={q}: sum|d| and 2*sum d^+ differ by '
                f'{cur["positive_part_gap"]:.2e} relative.')
        y, g = cur['y'], log(1.0/lam_star(n, q))
        deepest = deep_crossing(y, min(epss))
        if deepest is None:
            raise AssertionError(
                f'n={n} q={q}: no crossing at eps={min(epss):g} within '
                f'smax={cur["smax"]}. Raise the margin in deep_smax; do not '
                f'drop the target.')
        lo, hi = int(deepest) + 2, cur['smax'] - 1
        # GUARD (every n): has the curve floored?  Model-free.
        plateau = plateau_ratio(y, lo, hi)
        if abs(plateau - 1.0) > PLATEAU_TOL:
            raise AssertionError(
                f'n={n} q={q}: the decay rate over the second half of the '
                f'window past the deepest crossing is {plateau:.6f} of the '
                f'rate over the first half. The curve is flattening, which is '
                f'what round-off looks like in this gauge; the deep crossings '
                f'are not usable.')
        # DATUM (every n), ASSERTED only where the row claims to hold: does it
        # decay at the rate the row predicts?  A DIFFERENT question -- n=4
        # decays cleanly at 1.95x what the asymptotic row says, and calling
        # that a floor would be naming the wrong cause.
        rate = local_rate(y, lo, hi)
        want = expected_rate(n, q, lo, hi, c)
        scored = n >= FORM_MIN_N
        if scored and abs(rate/want - 1.0) > 0.005:
            raise AssertionError(
                f'n={n} q={q}: the local decay rate past the deepest crossing '
                f'is {rate:.6f} against the {want:.6f} the row predicts '
                f'(ln(1/lam_*)={g:.6f} minus the tau_1 term); ratio '
                f'{rate/want:.4f}. The plateau guard passed, so this is the '
                f'ROW being wrong at this n, not the curve being floored.')
        shown = {}
        for eps in epss:
            T = deep_crossing(y, eps)
            if T is None:
                raise AssertionError(f'n={n} q={q} eps={eps:g}: no crossing')
            tf = zero_form_depth(n, eps, q, c)
            r = None if tf is None else tf - T
            shown[eps] = (T, r)
            for notion in ('additive_strong', 'measurable_strong'):
                record(rows, n=n, q=q, notion=notion, value=T, eps=eps,
                       readout='depth_to_reach_exact',
                       label='weight-one mixed Pauli, (k,s) = (1,1)',
                       form=tf, residual=r, tau1=T - c['S']*log(n),
                       local_rate=rate, expected_rate=want,
                       local_rate_over_expected=rate/want,
                       plateau_ratio=plateau, form_scored=scored,
                       mass_residual=cur['mass_residual'],
                       positive_part_gap=cur['positive_part_gap'],
                       detailed_balance=cur['detailed_balance'],
                       smax=cur['smax'], tolerance=eps, cost_seconds=cost,
                       status=status if notion == 'additive_strong'
                       else status + ' (= additive_strong by prop:meas '
                                     'at k=2)',
                       note=note)
        print(f'{n:5d} {cur["smax"]:5d} {plateau:9.6f} '
              f'{rate/want:9.6f}{"" if scored else "*"} ' +
              ' '.join(f'{shown[10.0**-k][0]:9.4f}' for k in
                       (1, 5, 10, 15, 20)) +
              f' {shown[min(epss)][1]:+12.4f}')
    cap.check(tok)
    write(rows, f'deep_q{q}')


STAGES = {'gate': stage_gate,
          'sweep2': lambda: stage_sweep(2),
          'sweep3': lambda: stage_sweep(3),
          'sweep5': lambda: stage_sweep(5)}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: addstrong_deep.py <{"|".join(STAGES)}>')
    cap.hard_cap()
    STAGES[sys.argv[1]]()
