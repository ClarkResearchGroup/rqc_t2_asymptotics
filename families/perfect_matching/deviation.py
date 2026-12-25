#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The deviation route: propagate `w = R_b - pi_b`, reproject every step, read the
ratio at the end.

**FAMILY-INDEPENDENT; MARKED FOR PROMOTION** alongside `dense.py` --
`CONVENTIONS.md` section 2 puts "the boundary-stable delta-recursion" in
`shared/numerics.py`, which is where this belongs.  Nothing below mentions
perfect matchings.

WHY NOT PROPAGATE `R_b`.  `PATTERN.md` section 0.6 item 6: `R_b` and `pi` agree
to `1e-12` by depth ~25, so every functional of the deviation read off `R_b` is
a catastrophic cancellation, and the direct route dies near depth 35.  Carrying
the deviation moves the one subtraction against the reference into the initial
condition, where it is exact.

REPROJECTION IS NOT A MICRO-OPTIMISATION, and it is the thing most likely to be
deleted as one.  `w . 1 = 0` is exact in exact arithmetic and not in floating
point: `pi` is itself known only to `eps_mach`, so each step injects an
`O(eps_mach)` component along the stationary direction, and **that component is
multiplied by `lambda = 1` every step -- alone among the modes it never
decays.**  The trajectory then contracts normally until the true deviation
reaches the injected component's size and stops, around depth 30 regardless of
`n`.  Worse, the resulting floor is a CLEAN CONSTANT, so it passes the plateau
test that catches an ordinary roundoff floor.  The guard has to be the
projection itself.

WHICH GAUGE THIS IS, AND WHAT IT COSTS.  `PATTERN.md` offers two:

    additive   w = R_b - pi        invariant  w . 1 = 0     guard  w -= w.sum()*pi
    ratio      u = R_b/pi - 1      invariant  <pi, u> = 0   guard  u -= pi.dot(u)

This module carries the **additive** one, for a reason that is a shared-layer
limitation rather than a choice.  `w -> w K` is the ROW direction, which
`shared.kernels.apply_layer` implements.  The ratio gauge evolves as `u -> K u`
-- the FUNCTION direction -- and there is no shared applier for it; deriving it
via reversibility gives `K u = ((pi * u) K)/pi`, which is this gauge plus a
multiply-and-divide by `pi` at every step, i.e. strictly worse.

The cost of the substitution is real and is stated here rather than discovered
later.  `w`'s absolute roundoff is `~eps_mach * max_a w(a)`, and the readout
divides by `pi(a)`, so the ratio's error in the tail is
`~eps_mach * pi_max/pi_min`, which is `((q+1)/(q-1))^n = 3^n` at `q=2` in the
same-sign sector.  The ratio gauge would hold all components at comparable
magnitude and floor at `~eps_mach` independent of `n`.  **So this route's floor
grows with `n` and the ratio gauge's does not**; `floor_estimate` returns the
predicted floor and the caller must gate on it.  A `direction='function'`
option on `apply_layer` would remove the limitation entirely -- proposed to
`main`, not implemented here, because `shared/` is kept family-independent.
"""

import numpy as np

from shared import kernels as K_

from .dense import _bits


def references(n, q, sector, rows):
    """ `pi_b` for each carried row `b`, stacked as `(2^n, len(rows))`.

    The same-sign sector has **two** stationary measures, one per parity class
    of `|b|`, and which one a row relaxes to depends on where it started
    (`PATTERN.md` section 0.1).  Reaching for "the" stationary measure is the
    recurring error here, so the reference is built per row rather than once.
    """
    if sector == 'same':
        pis = [K_.stationary(n, q, 'same', 0), K_.stationary(n, q, 'same', 1)]
        return np.stack([pis[bin(b).count('1') & 1] for b in rows], axis=1)
    pi = K_.stationary(n, q, 'mixed')
    return np.stack([pi for _ in rows], axis=1)


def initial(n, q, sector, rows):
    """ `w_0 = delta_b - pi_b` per carried row, shaped for `apply_layer`. """
    N = 1 << n
    PI = references(n, q, sector, rows)
    W = -PI.copy()
    for k, b in enumerate(rows):
        W[b, k] += 1.0
    return W.reshape((2,)*n + (len(rows),)), PI


def run(n, q, sector, gatesets, depths, rows=None, reproject=True):
    """ `{T: u}` with `u[a, k] = R_{b_k}(a)/pi_{b_k}(a) - 1` on the support.

    `reproject=False` exists so the guard can be ABLATED rather than trusted:
    the failure it prevents is a clean constant floor that passes the plateau
    test, so the only convincing evidence that the projection matters is the
    two curves side by side.
    """
    depths = sorted(set(int(t) for t in depths))
    rows = list(range(1 << n)) if rows is None else list(rows)
    W, PI = initial(n, q, sector, rows)
    flat = PI.reshape(-1, len(rows))
    support = flat > 0

    out = {}
    for t in range(1, depths[-1] + 1):
        W = K_.apply_layer(W, gatesets, q, sector)
        if reproject:
            v = W.reshape(-1, len(rows))
            v -= v.sum(axis=0)*flat
        if t in depths:
            v = W.reshape(-1, len(rows))
            out[t] = np.where(support, v/np.where(support, flat, 1.0), 0.0)
    return out


def run_direct(n, q, sector, gatesets, depths, rows=None):
    """ The same curve without the deviation trick: propagate `R_b`, subtract
    `pi` at the end.  Present only to be compared against `run` -- it is what
    `PATTERN.md` section 0.6 item 6 says dies near depth 35. """
    from .dense import initial_rows
    depths = sorted(set(int(t) for t in depths))
    rows = list(range(1 << n)) if rows is None else list(rows)
    S = initial_rows(n)[..., rows]
    PI = references(n, q, sector, rows)
    support = PI > 0
    out = {}
    for t in range(1, depths[-1] + 1):
        S = K_.apply_layer(S, gatesets, q, sector)
        if t in depths:
            v = S.reshape(-1, len(rows))
            out[t] = np.where(support, (v - PI)/np.where(support, PI, 1.0), 0.0)
    return out


def floor_estimate(n, q, sector):
    """ The predicted roundoff floor of `run`'s ratio readout.

    `eps_mach * pi_max/pi_min` -- the price of carrying the additive gauge and
    dividing at the end (see the module docstring).  A curve below this is
    noise and any amplitude read off it is meaningless; `PATTERN.md` section
    0.6 item 6 requires this gate **together with** a plateau test, never alone,
    because roundoff is not monotone in depth.
    """
    if sector == 'same':
        pi = K_.stationary(n, q, 'same', 0)
    else:
        pi = K_.stationary(n, q, 'mixed')
    nz = pi[pi > 0]
    return float(np.finfo(float).eps*nz.max()/nz.min())


def functionals(u, rows):
    """ `(pair, diagonal)` per carried row: `max_a |u|` and `|u(b)|`.

    Both, always.  Their equality is the **diagonal collapse**, which is a
    theorem for this family and not in general (`PATTERN.md` section 0.2), so
    it is returned to be tested rather than assumed.
    """
    pair = np.abs(u).max(axis=0)
    diag = np.array([abs(u[b, k]) for k, b in enumerate(rows)])
    return pair, diag
