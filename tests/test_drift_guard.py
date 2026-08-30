"""
Tier-3 (`CONVENTIONS.md` section 6): the pre-projection drift guard, pinned in
the REFUTED direction -- a planted failure that the guards it is supposed to
complement do not see.

WHY THIS IS SYNTHETIC AND IMPORTS NO FAMILY.  The property is general: on any
reversible lumped chain carried in the ratio gauge, `<pi, u>` is identically
zero, and the residual it leaves is weighted by `1/pi[start]` where the
stationarity residual is weighted by `1/pi.max()`.  Pinning that on
`perfect_matching`'s pair chain would pin it to a family's current API, which is
the accidental-coupling failure this project has already had twice
(`test_declared_but_unimplemented_raises_its_own_error`,
`test_every_argmax_is_reported_with_a_tie_count`).  The chain below is a
birth--death chain built here, so this file can only go red if the *property*
goes red.

EVERY ASSERTION BELOW HAS A CONTROL.  A guard shown firing without a clean case
shown silent is not shown to be a guard -- it might fire on everything.
"""

import numpy as np
import pytest


TOL = 1e-12


def reversible_chain(N=12, r=0.35):
    """ A reversible birth--death chain and its stationary measure.

    `pi_h ~ C(N,h) r^h`, so `pi.max()/pi.min()` is `2.8e6` at the default
    parameters -- the dynamic range is the whole point, since it is the factor
    between the two norms this file is about.
    """
    from math import comb
    pi = np.array([comb(N, h)*r**h for h in range(N + 1)], float)
    pi /= pi.sum()
    L = np.zeros((N + 1, N + 1))
    for h in range(N + 1):
        if h + 1 <= N:
            L[h, h + 1] = 0.45*(N - h)/N
        if h - 1 >= 0:
            L[h, h - 1] = 0.45*h/N
    F = 0.5*(pi[:, None]*L + (pi[:, None]*L).T)      # symmetrise the flow
    L = F/pi[:, None]
    L[np.arange(N + 1), np.arange(N + 1)] += 1.0 - L.sum(axis=1)
    return L, pi


def stationarity_residual(L, pi):
    """ `assert_lumping`'s guard 4, in its `pi.max()`-relative norm. """
    return float(np.abs(pi @ L - pi).max()/pi.max())


def balance_residual(L, pi):
    F = pi[:, None]*L
    return float(np.abs(F - F.T).max()/np.abs(F).max())


def drift(L, pi, start, T=80):
    """ `(abs, rel)` pre-projection drift, worst over `T` depths, ratio gauge
    with the reprojection of `PATTERN.md` 0.6 item 6. """
    u = -np.ones(len(pi))
    u[start] += 1.0/pi[start]
    a = r = 0.0
    for _ in range(T):
        u = L @ u
        d = float(pi @ u)
        m = float(np.abs(u).max())
        a = max(a, abs(d))
        r = max(r, abs(d)/m if m > 0 else 0.0)
        u = u - d                                    # reproject, every step
    return a, r


def plant(L, pi, start, eps):
    """ Move `eps` of the lightest state's transition mass onto `start`.

    Row-stochasticity is preserved exactly, so this is invisible to the row-sum
    guard by construction; it breaks stationarity, and it breaks it in the one
    direction the deviation gauge magnifies.
    """
    bad = L.copy()
    i = int(np.argmin(pi))
    row = bad[i].copy()
    row[start] = -1.0                                # never donate from start
    j = int(np.argmax(row))
    bad[i, j] -= eps
    bad[i, start] += eps
    return bad


def test_clean_chain_is_silent_in_both_norms():
    """ THE CONTROL. Without it, nothing below shows a guard rather than a
    tripwire that fires on everything. """
    L, pi = reversible_chain()
    start = int(np.argmin(pi))
    assert stationarity_residual(L, pi) < TOL
    assert balance_residual(L, pi) < TOL
    a, r = drift(L, pi, start)
    assert a < TOL and r < TOL, (a, r)


def test_row_stochasticity_survives_the_plant():
    """ The plant must be invisible to the guard it is not aimed at, or the
    experiment is measuring the wrong thing (C5: verify the counterexample
    actually violates the hypothesis, and only that one). """
    L, pi = reversible_chain()
    bad = plant(L, pi, int(np.argmin(pi)), 1e-4)
    assert np.abs(bad.sum(axis=1) - 1.0).max() < 1e-15
    assert abs(pi.sum() - 1.0) < 1e-15


def test_absolute_drift_catches_what_the_pi_max_norm_passes():
    """ THE REASON THE GUARD EXISTS AT ALL (audit C18/F33).

    The stationarity and detailed-balance residuals divide by `pi.max()`; the
    drift divides by nothing and the deviation starts at `1/pi[start]`.  So a
    violation planted on the lightest state is `pi.max()/pi[start]` times more
    visible to the drift -- and at some `eps` that is the difference between
    passing and failing at one tolerance.
    """
    L, pi = reversible_chain()
    start = int(np.argmin(pi))
    ratio = pi.max()/pi[start]
    assert ratio > 1e5, ratio                        # the amplification is real

    caught = []
    for eps in (1e-4, 1e-6, 1e-8, 1e-10):
        bad = plant(L, pi, start, eps)
        s = stationarity_residual(bad, pi)
        b = balance_residual(bad, pi)
        a, _ = drift(bad, pi, start)
        assert a > 10*s, (eps, a, s)                 # amplified, every eps
        if s < TOL and b < TOL and a > TOL:
            caught.append((eps, s, b, a))
    assert caught, 'no eps separated the two norms; the chain lost its range'


def test_neither_drift_form_can_replace_the_other():
    """ The correction C18 made to its own recommendation, in both directions.

    The brief for this task said to install `|<pi,u>|/max|u|` *because* the
    absolute form expires -- treating the two as one guard with a better
    normalisation.  They are not.  `abs` carries the `1/pi[start]`
    amplification and decays with the deviation; `rel` gives part of the
    amplification back and decays far more slowly.  So each has a regime where
    it is the only one above tolerance, and this test pins one case of each.
    """
    L, pi = reversible_chain()
    start = int(np.argmin(pi))

    def per_depth(M, T):
        u = -np.ones(len(pi))
        u[start] += 1.0/pi[start]
        out = []
        for _ in range(T):
            u = M @ u
            d = float(pi @ u)
            m = float(np.abs(u).max())
            out.append((abs(d), abs(d)/m if m > 0 else 0.0))
            u = u - d
        return out

    # (i) ABS ONLY.  A violation small enough that the deviation-relative form
    #     never clears the tolerance, while the absolute one clears it by six
    #     orders at every depth.
    seq = per_depth(plant(L, pi, start, 1e-6), 120)
    assert max(a for a, _ in seq) > 1e-7
    assert max(r for _, r in seq) < TOL

    # (ii) REL ONLY.  The same guard at depth: `abs` has decayed through the
    #      tolerance and `rel` has not.  This is the expiry, and it is why
    #      "run it at every depth" needs the scale-free form beside it.
    seq = per_depth(plant(L, pi, start, 1e-3), 120)
    assert seq[-1][0] < TOL < seq[-1][1]

    # and the decay rates that produce both, measured: `abs` falls by ~5.7e11
    # over 120 depths where `rel` falls by ~60.
    d_abs = seq[0][0]/seq[-1][0]
    d_rel = seq[0][1]/seq[-1][1]
    assert d_abs > 1e6*d_rel, (d_abs, d_rel)

    # THE CONTROL for both: on the clean chain neither form fires at any depth.
    clean = per_depth(L, 120)
    assert max(a for a, _ in clean) < TOL
    assert max(r for _, r in clean) < TOL


@pytest.mark.parametrize('eps', [1e-3, 1e-6])
def test_the_guard_is_dead_if_taken_after_the_reprojection(eps):
    """ F32, as a test rather than a sentence: post-projection the same sum is
    `(sum pi - 1)(1 - <pi,u>)`, so with `sum pi = 1` it is identically zero on
    a corrupted chain, at every depth.  This is the check that must NOT be
    installed, pinned so it cannot be reinstalled by accident.
    """
    L, pi = reversible_chain()
    start = int(np.argmin(pi))
    bad = plant(L, pi, start, eps)
    u = -np.ones(len(pi))
    u[start] += 1.0/pi[start]
    pre = post = 0.0
    for _ in range(40):
        u = bad @ u
        pre = max(pre, abs(float((pi*(1.0 + u)).sum()) - 1.0))
        u = u - float(pi @ u)
        post = max(post, abs(float((pi*(1.0 + u)).sum()) - 1.0))
    assert pre > TOL, pre                            # alive before
    assert post < 1e-14, post                        # dead after
