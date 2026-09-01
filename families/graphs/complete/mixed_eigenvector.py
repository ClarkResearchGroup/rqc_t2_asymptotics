#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` 2.5b for `graphs/complete`, **MIXED sector** -- the dominant
eigenspace as an object, before anything is read off it.  The same-sign sector's
2.5b is `eigenvector.py`; **nothing here is transported from there**, and the
two forms are compared only at the end, as a report.

THE ANSWER IS NOT ONE FUNCTION.  The mixed top is an `r = 2` cluster
(`README.md` result 3), so 2.5b asks for the **cluster projector**.  It splits,
canonically and at every `q`, into two class functions of the Hamming weight
`|a|` -- the `S_n`-invariance makes every mixed eigenvector a class function,
and the top two are in the trivial isotypic, both measured below:

    P_cluster  =  |u_bulk><u_bulk|  +  |u_trap><u_trap|      (in L^2(pi))

  * `u_trap` -- the normalised INDICATOR of the weight-1 Pauli shell
    `|a| = n-1`.  Exact, closed form, no approximation:
    `u_trap(a) = 1{|a| = n-1} / sqrt(pi(shell))`, `pi(shell) = n(q^2-1)/(q^2n-1)`.
    It is exponentially large at the one shell it lives on and zero elsewhere.

  * `u_bulk` -- with `y = |a|/n`, `c_q = sqrt(q^2-1)/q^2`,

        u_bulk(a) = sqrt(n) c_q (q^2 y - 1) * n/(n - |a| - 1)
                  = sqrt(n) [ (q^2 y - 1)/sqrt(q^2-1) ] x Psi(y),
        Psi(y) = (q^2-1) / (q^2 (1-y))        [in the continuum, Psi(ybar) = 1]

    a degree-1 Krawtchouk mode times a **Moebius tilt**, `ybar = q^-2`.  Same
    shape class as the same-sign profile and **not the same function**: the
    same-sign tilt's pole sits at `y = -(q-1)/2`, off the label range, while
    this one's pole sits AT `y = 1` -- on the boundary of the range, one step
    past the trap.  One approximation (smoothness on the scale `1/n` in the
    bulk, matched to the exact boundary recursion), no fitted constant.

WHY THE TWO ARE DEGENERATE, exactly, and it is the whole mechanism.  The chain
in `m = n - |a|` has escape rate `dn = 2 m w0/n + O(n^-2)` from shell `m`, with
`w0 = (q^2-1)/(q^2+1)`, and up-rate `O(n^-2)`.  So shell `m = 1` -- the weight-1
Pauli shell -- leaves at rate exactly `2 w0/n`, while the bulk relaxes at
`theta_1/n`.  And

        theta_1 = 2(q^2-1)/(q^2+1) = 2 w0        EXACTLY, at every q.

The trap's escape rate *is* the bulk rate.  That is why there is a cluster here
and an isolated top in the same-sign sector, and it is an identity rather than a
coincidence of one `q`.  It repeats up the spectrum: shell `m = j` escapes at
`2 j w0/n = j theta_1/n`, which is level `j`'s bulk rate, so **every level of
the mixed top is doubly degenerate** -- measured for `j = 1..8`, `q = 2, 3`.

THE BOUNDARY RECURSION IS WHERE BOTH MEMBERS COME FROM.  In the boundary region
`m = O(1)` the eigenvalue equation is, to leading order in `1/n`,
`m (f(m+1) - f(m)) = -nu f(m)` with `nu = theta/(2 w0)`.  At `nu = j` its two
solutions are `f(m) = Gamma(m-j)/Gamma(m)` -- a pole at `m = 1..j`, matching the
bulk's `(n/m)^j` -- and the solution supported on `m <= j`.  At `j = 1` those
are `1/(m-1)` and `delta_{m,1}`: the bulk member and the trap.  So the `n-|a|-1`
in the form above is **derived, not fitted**, and it is what makes the form
uniform down to the extremal label: dropping it for the continuum `1/(1-y)`
costs a factor `m/(m-1)` -- a factor of **2 at `m = 2`, not shrinking with `n`**
(ablation below).

THE INDIVIDUAL EIGENVECTORS ARE `(u_bulk +- u_trap)/sqrt2` and are NOT the
object to quote.  The splitting is `Theta(q^-n)`, so above some `n` the pair is
at the float64 floor and `eigh` returns an arbitrary basis of the plane.

  **That `n` is per-`q` and it is measured, not remembered** (`stage_basis_wall`;
  an earlier version of this line said `n >= 32 (q=2)` / `n >= 16 (q>=4)` and
  **both halves were wrong** -- at `q=2, n=32` the splitting is `3.1e-8`, eight
  decades above the floor, and at `q=4, n=16` it is `1.3e-7`).  Measured
  `lambda_1 - lambda_2`, and the eigenvector rotation `eps_mach/split` it
  implies:

  | `q` | last `n` with the basis determined | first `n` at the floor |
  |---|---|---|
  | 2 | 48 (`7.8e-13`, rotation `2.8e-4`) | 64 (`0.0`); `n=56` is `3.7e-15`, rotation `6e-2` -- already gone |
  | 3 | 32 (`3.3e-13`, rotation `6.7e-4`) | 40 (`1.1e-16`) |
  | 4 | 24 (`3.4e-12`, rotation `6.4e-5`) | 32 (`1.1e-16`) |
  | 5 | 16 (`6.6e-9`); `n=24` is `2.8e-14`, rotation `7.8e-3` | 32 (`2.2e-16`) |

  So the wall runs `56 / 40 / 32 / 32` at `q = 2,3,4,5` and NOT `32 / . / 16 /
  16`.  Nothing here reads an individual mode at any `n`, so no published number
  moved; the sentence was the defect.  Each eigenvector
puts `~1/2` of its `L^2(pi)` mass on the trap shell with **opposite signs**,
which is `additive.py`'s "nearly opposite coefficients at the argmax" and is why
`additive_strong` has no constant amplitude.  Everything below is quoted on the
projector or on the two canonical members, never on `u_1` and `u_2` separately.

WHAT FALLS OUT, beyond the eigenvector itself:

  * **`additive_strong`'s slope `b(n)`, previously `[F]`** (`additive.py`'s
    `eps_a^mixed(T) = lambda_1^T b(n) (T - T_0(n))`).  The two members have
    EQUAL diagonals in the effective `2x2` -- that is the degeneracy identity
    above -- so the pair's splitting is twice the off-diagonal, and `u_bulk`
    vanishing at the trap shell (Dirichlet) plus `up[n-1] = 0` leaves that
    off-diagonal a single term:

        lambda_1 - lambda_2 = 2 sqrt(pi(shell)) dn[n-1] |u_bulk(n-2)|
        b(n) = dn[n-1] |u_bulk(n-2)| E_pi|u_bulk| / lambda_1
             -> c_q sqrt(n),  c_q = 2 (q^2-1)^{5/2} sqrt(2/pi)/(q^2 (q^2+1))

    `sqrt(pi(shell))` cancels between the two lines, so `b` carries nothing
    exponential in `n` even though both of its factors do.  `stage_tunnelling`
    checks the splitting against `eigh` where `eigh` can still see it;
    `stage_b_derived` checks `b` against the fit at `q = 2,3,4,5`,
    `n = 24..256`, in two ablation levels.  `T_0` is NOT derived here.

  * `n(1-lambda_j) -> j theta_1 = j 2(q^2-1)/(q^2+1)`, the same ladder as the
    same-sign sector -- **derived here from the mixed chain's own ODE**, with no
    eigenvalue put in and nothing carried across the sectors.
  * `relative_strong`'s `kappa_q`, previously `[F]` (a decimal recognised at
    four `q`): the trap direction is `e_{n-1}` only up to a leak into the level
    below, and second-order perturbation theory on the symmetrised gauge gives

        1 - ||P e_{n-1}||^2  =  S[n-1,n-2]^2 / (theta_1/n)^2  =  2 w1/(w0 n)
                             =  2/((q^2-1) n)  =  kappa_q/n,

    which is exactly the recorded `kappa_q = 2/(q^2-1)`.  Measured below at
    `q = 2,3,4,5`.

TWO ROUTES FOR THE EXACT BULK MEMBER, AND THE `eigh` ONE HAS A TAIL WALL.
`u_bulk` is defined without reference to a basis of the near-degenerate plane:
it is the top eigenvector of the chain **killed at the trap** (Dirichlet at
`|a| = n-1`), a simple eigenvalue with an `O(1/n)` gap and therefore well
conditioned.  That agrees with `P e_{n-1}`'s orthogonal complement inside the
cluster to `2e-15` (`stage_projector`).  Reading `v = phi/sqrt(Pi)` off the
`eigh` route is `PATTERN.md` 0.6 item 4's eigenvector tail: `Pi` decays like
`q^-2n` at large `|a|`, so past `n ~ 64` most components are noise and the
refusal bound says which.  `shoot()` -- the three-term recurrence run from each
end toward the peak of `pi` -- has no such wall and is what the pointwise check
uses; its own self-mismatch is reported and is this route's wall (it degrades
with `q`, reaching `3.6e-1` at `q = 5, n = 512`).
"""

import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sla
from scipy.special import gammaln

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import budget as cap                                   # noqa: E402
from families.graphs.complete import chains                        # noqa: E402
from families.graphs.complete import phase0                        # noqa: E402
from families.graphs.complete import spectral                      # noqa: E402


# --------------------------------------------------------------- the form
def mixed_weights(q):
    """ `(w0, w1)` of the mixed one-gate kernel, as `chains._orbit_triples`
    uses them: `w1 = 1/(q^2+1)`, `w0 = (q^2-1)/(q^2+1)`. """
    return (q*q - 1.0)/(q*q + 1.0), 1.0/(q*q + 1.0)


def theta_1(q):
    """ `lim n(1-lambda_1) = 2 w0 = 2(q^2-1)/(q^2+1)`.

    Derived from the mixed chain's own drift ODE below, NOT read off the
    same-sign sector.  That the two sectors' constants coincide is a result
    (`stage_ladder`), not an input. """
    return 2.0*(q*q - 1.0)/(q*q + 1.0)


def kappa(q):
    """ `kappa_q = 2 w1/w0 = 2/(q^2-1)`: the trap direction's leak out of the
    cluster, `1 - ||P e_{n-1}||^2 = kappa_q/n`. """
    return 2.0/(q*q - 1.0)


def G_bulk(n, h, q):
    """ The bulk member as a function on labels: `u_bulk(a) = G_bulk(n,|a|,q)`.

    The `n - h - 1` (rather than `n - h`) is the boundary recursion's exact
    factor -- see the module docstring; `stage_pointwise` ablates it. """
    c = np.sqrt(q*q - 1.0)/(q*q)
    h = np.asarray(h, dtype=float)
    return np.sqrt(n)*c*(q*q*h/n - 1.0)*n/(n - h - 1.0)


def G_continuum(n, h, q):
    """ ABLATION 1: the same profile with the boundary factor coarsened to the
    continuum `1/(1-y)`.  Correct in the bulk, wrong by `m/(m-1)` at
    `m = n - h = O(1)` -- a factor 2 at the last live shell, flat in `n`. """
    c = np.sqrt(q*q - 1.0)/(q*q)
    h = np.asarray(h, dtype=float)
    return np.sqrt(n)*c*(q*q*h/n - 1.0)*n/(n - h)


def G_untilted(n, h, q):
    """ ABLATION 2: the degree-1 Krawtchouk mode with the Moebius tilt dropped,
    `Psi -> 1`.  This is the same ablation `eigenvector.py` runs same-sign. """
    h = np.asarray(h, dtype=float)
    return np.sqrt(n)*(q*q*h/n - 1.0)/np.sqrt(q*q - 1.0)


def trap_log_mass(n, q):
    """ `log pi(shell |a| = n-1)` in CLASS-MASS coordinates: the shell holds `n`
    labels and `pi(a) ~ (q^2-1)^{#zeros}`, so the class mass is
    `n(q^2-1)/(q^{2n}-1)`.  `u_trap = 1{|a|=n-1}/sqrt(pi(shell))`.

    Written as `2n log q + log1p(-q^{-2n})` rather than `log(q^{2n} - 1)`:
    `q^{2n}` overflows float64 at `n = 512` (`q = 2`) and the naive form then
    returns `-inf` for a perfectly ordinary probability.  NAME THE COORDINATE
    (`PATTERN.md` 0.6 item 3): this is the CLASS mass, `n` times the per-label
    `pi_b(b) = (q^2-1)/(q^{2n}-1)` that `relative_strong` quotes. """
    return (np.log(n) + np.log(q*q - 1.0)
            - 2.0*n*np.log(q) - np.log1p(-float(q)**(-2.0*n)))


# ------------------------------------------------------- the exact chain
def rates(n, q):
    """ `(h, up, dn, log Pi)` for the mixed weight chain on the NON-ABSORBING
    class, `h = |a| = 0..n-1`, `log Pi` normalised there.

    Derived by counting pairs, exactly as `chains._orbit_triples` does for
    `h = 0`; `stage_chain_gate` measures the two against each other.  `up` and
    `dn` move `|a|` by one -- the mixed sector has no parity decomposition
    (`spectral.py`'s A7 note) -- and `up[n-1] = 0`, which is the all-ones label
    being unreachable rather than merely absorbing.
    """
    w0, w1 = mixed_weights(q)
    h = np.arange(n).astype(float)
    up = 2.0*(n - h)*(n - h - 1.0)*w1/(n*(n - 1.0))
    dn = 2.0*h*(n - h)*w0/(n*(n - 1.0))
    lp = (gammaln(n + 1) - gammaln(h + 1) - gammaln(n - h + 1)
          + (n - h)*np.log(q*q - 1.0))
    m = lp.max()
    lp = lp - (m + np.log(np.exp(lp - m).sum()))
    return h, up, dn, lp


def chain_matrix(n, q):
    h, up, dn, lp = rates(n, q)
    W = np.zeros((n, n))
    for i in range(n):
        W[i, i] = 1.0 - up[i] - dn[i]
        if i + 1 < n:
            W[i, i + 1] = up[i]
        if i - 1 >= 0:
            W[i, i - 1] = dn[i]
    return W, h, up, dn, lp


def cluster_projector(n, q):
    """ `(lambda_1, lambda_2, P, e)`: the `r = 2` cluster projector in the
    SYMMETRISED gauge, and the trap unit vector `e = e_{n-1}`.

    `PATTERN.md` 0.3: at `r > 1` compute the projector, never two amplitudes and
    a difference.  `P` is conditioned by `g_out` (which is `theta_1/n` here, see
    `stage_ladder`) and not by the pair's own splitting, which is at the float64
    floor over most of this grid. """
    W, h, up, dn, lp = chain_matrix(n, q)
    S = spectral.symmetrised(W)
    val, vec = sla.eigh(S)
    o = np.argsort(val)[::-1]
    U = vec[:, o[1:3]]
    e = np.zeros(n)
    e[-1] = 1.0
    return float(val[o[1]]), float(val[o[2]]), U @ U.T, e


def dirichlet_bulk(n, q):
    """ `(lambda, phi, log Pi)` -- the bulk member, as the top eigenpair of the
    chain KILLED at the trap shell (`|a| = n-1` deleted from the state space,
    its rate left in place as a killing rate).

    THIS IS THE BASIS-FREE DEFINITION.  The two eigenvectors of the cluster are
    an arbitrary basis of a plane whose splitting is `Theta(q^-n)`; this one is
    a simple eigenvalue of a different matrix, gapped by `theta_1/n`, and it
    agrees with `P e_{n-1}`'s orthogonal complement inside the cluster to
    `2e-15` (`stage_projector`).  Returned in the symmetrised gauge. """
    W, h, up, dn, lp = chain_matrix(n, q)
    S = spectral.symmetrised(W)[:n - 1, :n - 1]
    val, vec = sla.eigh(S)
    o = np.argsort(val)[::-1]
    phi = vec[:, o[1]]
    if phi[0] > 0:
        phi = -phi
    return float(val[o[1]]), phi, lp[:n - 1]


def shoot(n, q, lam):
    """ The exact bulk member by two-sided three-term recurrence, normalised
    `sum_h Pi(h) v(h)^2 = 1` in logs.  Returns `(v, mismatch)`.

    Boundary conditions: `v(-1)` absent at the bottom (the `h = 0` equation has
    `dn = 0`), and `v(n-1) = 0` at the top -- the Dirichlet condition that
    defines the bulk member.  Matched near the peak of `pi` at `h = n/q^2`,
    which is the direction in which the spurious solution decays from each side.

    `mismatch` -- the relative disagreement of the two shots one step off the
    match point -- is this route's own wall and it degrades with `q`.
    """
    h, up, dn, lp = rates(n, q)
    N = n - 1
    f = np.zeros(N)
    f[0] = 1.0
    f[1] = f[0]*(1.0 + (lam - 1.0)/up[0])
    for i in range(1, N - 1):
        f[i + 1] = f[i] + ((lam - 1.0)*f[i] + dn[i]*(f[i] - f[i - 1]))/up[i]
        if abs(f[i + 1]) > 1e250:
            break
    b = np.zeros(N)
    b[N - 1] = 1.0
    b[N - 2] = b[N - 1]*(1.0 + ((lam - 1.0) + up[N - 1])/dn[N - 1])
    for i in range(N - 2, 0, -1):
        b[i - 1] = b[i] + ((lam - 1.0)*b[i] + up[i]*(b[i] - b[i + 1]))/dn[i]
        if abs(b[i - 1]) > 1e250:
            break
    peak = int(round(n/(q*q)))
    lo = max(1, peak - int(2*np.sqrt(n)))
    hi = min(N - 1, peak + int(2*np.sqrt(n)) + 1)
    win = np.arange(lo, max(lo + 1, hi))
    im = int(win[np.argmax(np.abs(f[win]*b[win]))])
    sc = f[im]/b[im]
    mismatch = float(abs(sc*b[im + 1]/f[im + 1] - 1.0))
    v = np.concatenate([f[:im + 1], sc*b[im + 1:]])
    lg = 2.0*np.log(np.abs(v) + 1e-320) + lp[:N]
    m = lg.max()
    lognorm = 0.5*(m + np.log(np.exp(lg - m).sum()))
    v = np.sign(v)*np.exp(np.log(np.abs(v) + 1e-320) - lognorm)
    if v[0] > 0:
        v = -v
    return v, mismatch


def exact_bulk(n, q):
    """ `(lambda, v, log Pi, mismatch)`: eigenvalue from the symmetrised
    Dirichlet solve, eigenvector from the recurrence (no tail wall). """
    lam, phi, lp = dirichlet_bulk(n, q)
    v, mm = shoot(n, q, lam)
    return lam, v, lp, mm


# ------------------------------------------------------------- the stages
def stage_chain_gate(verbose=True):
    """ Tooth 0: the analytic chain used everywhere below IS the production
    lumped chain (`chains.orbit_transition(n, 0, q, 'mixed')`), and its
    reference measure IS the production one.  Nothing here may be quoted before
    this passes. """
    out = []
    for n in (6, 9, 12, 24):
        for q in (2, 3, 5):
            Wp = chains.orbit_transition(n, 0, q, 'mixed')
            W, h, up, dn, lp = chain_matrix(n, q)
            dk = float(np.abs(Wp[:n, :n] - W).max())
            leak = float(np.abs(Wp[:n, n]).max())
            lpp = chains.log_reference_masses(n, 0, q, 'mixed')[:n]
            lpp = lpp - (lpp.max() + np.log(np.exp(lpp - lpp.max()).sum()))
            dm = float(np.abs(lpp - lp).max())
            out.append(dict(n=n, q=q, kernel_max_abs=dk, log_measure_max_abs=dm,
                            leak_into_all_ones=leak))
            if verbose:
                print(f'  n={n:>3} q={q}: kernel {dk:.2e}, log measure '
                      f'{dm:.2e}, flux into the all-ones label {leak:.2e}')
            assert dk < 1e-13 and dm < 1e-12, 'analytic chain != production'
            assert leak == 0.0, 'the all-ones label is reachable -- not a class'
    return out


def stage_label_gate(verbose=True):
    """ Tooth 1: the object above is the mixed sector's dominant eigenvector
    **as a function on the `2^n` labels**, not merely of a lumped chain.

    Two things measured on the dense `2^n` kernel (`phase0.production_kernel`,
    which is the file's independent-oracle-gated route):
      * `u(a) = v(|a|)` satisfies `K u = lambda u` over all `2^n` labels;
      * the top two eigenvalues of `K` restricted to the non-absorbing class are
        **simple** and equal the weight chain's, so the whole cluster is in the
        trivial `S_n`-isotypic -- i.e. both members are class functions of the
        Hamming weight, which is the claim this whole file rests on.
    """
    out = []
    for n in (6, 8):
        for q in (2, 3):
            Kd = phase0.production_kernel(n, q, 'mixed')
            wts = np.array([bin(a).count('1') for a in range(1 << n)])
            keep = wts < n                      # drop the absorbing all-ones
            ev = np.sort(sla.eigvals(Kd[np.ix_(keep, keep)]).real)[::-1]
            W, h, up, dn, lp = chain_matrix(n, q)
            evw = np.sort(sla.eigh(spectral.symmetrised(W),
                                   eigvals_only=True))[::-1]
            d12 = float(max(abs(ev[1] - evw[1]), abs(ev[2] - evw[2])))
            simple = float(min(ev[1] - ev[2], ev[2] - ev[3]))
            lam, phi, lpb = dirichlet_bulk(n, q)
            v = phi*np.exp(-0.5*lpb)
            u = np.zeros(1 << n)
            live = keep & (wts < n - 1)
            u[live] = v[wts[live]]
            r = Kd @ u - lam*u
            res = float(np.abs(r[live]).max()/np.abs(u[live]).max())
            out.append(dict(n=n, q=q, top2_dense_vs_weight_chain=d12,
                            min_separation_around_the_pair=simple,
                            bulk_eigen_residual_on_labels=res))
            if verbose:
                print(f'  n={n} q={q}: dense-2^n top pair vs the weight chain '
                      f'{d12:.2e}; the pair is simple and separated by '
                      f'{simple:.2e}; |Ku - lam u|/max|u| over labels {res:.2e}')
            assert d12 < 1e-9, 'the top pair is NOT in the trivial isotypic'
            assert res < 1e-9, 'v(|a|) is not an eigenvector on labels'
    return out


def stage_ladder(ns=(64, 128, 256), qs=(2, 3), levels=8, verbose=True):
    """ The whole top of the mixed spectrum is DOUBLY degenerate, and the ladder
    is `n(1-lambda_j) -> j theta_1` with `theta_1 = 2(q^2-1)/(q^2+1)`.

    Also the number `r = 2` needs: the gap below the cut, `lambda_2 -
    lambda_3`, which is `theta_1/n` here -- `Theta(1/n)` and not `Theta(q^-n)`,
    so the cut falls between distinct levels (`auditor_suggestions.md` F77). """
    out = []
    for q in qs:
        th = theta_1(q)
        for n in ns:
            W, h, up, dn, lp = chain_matrix(n, q)
            ev = np.sort(sla.eigh(spectral.symmetrised(W),
                                  eigvals_only=True))[::-1]
            nl = [float(n*(1 - ev[j])) for j in range(1, levels + 1)]
            pair = [float(abs(nl[2*k] - nl[2*k + 1])) for k in range(levels//2)]
            out.append(dict(n=n, q=q, theta_1=th, n_gap=nl,
                            within_pair=pair,
                            ladder_ratio=[nl[2*k]/((k + 1)*th)
                                          for k in range(levels//2)],
                            gap_below_the_cut=float(ev[2] - ev[3]),
                            n_times_gap_below=float(n*(ev[2] - ev[3]))))
            if verbose:
                print(f'  q={q} n={n:>4}: n(1-lam_j) = '
                      + ' '.join(f'{x:.4f}' for x in nl)
                      + f'   | j*theta_1 = '
                      + ' '.join(f'{(k+1)*th:.3f}' for k in range(levels//2))
                      + f'   | n(lam_2-lam_3) = {n*(ev[2]-ev[3]):.4f}')
    return out


def stage_projector(ns=(32, 64, 128, 256), qs=(2, 3, 4, 5), verbose=True):
    """ The projector decomposition, and `kappa_q` out of it.

    Three numbers, all on `P` and never on `u_1`, `u_2` separately:
      * `||P e||^2` -- the trap shell's share of the cluster's two units of
        `L^2(pi)` mass.  `-> 1`, i.e. exactly half the cluster.
      * `n(1 - ||P e||^2)` against `kappa_q = 2/(q^2-1)`.
      * `|| P - bb^T - tt^T ||`, with `t = Pe/||Pe||` and `b` the Dirichlet bulk
        member: zero by construction only if `b` really is the cluster's second
        direction, which is the claim being measured.
    """
    out = []
    for q in qs:
        kq = kappa(q)
        for n in ns:
            lam1, lam2, P, e = cluster_projector(n, q)
            t = P @ e
            w = float(t @ t)
            t = t/np.linalg.norm(t)
            _, phi, _ = dirichlet_bulk(n, q)
            b = np.zeros(n)
            b[:n - 1] = phi
            b = b - (b @ t)*t
            b = b/np.linalg.norm(b)
            resid = float(np.abs(P - np.outer(b, b) - np.outer(t, t)).max())
            out.append(dict(n=n, q=q, trap_weight=w, deficit=1 - w,
                            n_times_deficit=float(n*(1 - w)), kappa_q=kq,
                            ratio=float(n*(1 - w)/kq),
                            projector_residual=resid,
                            splitting=float(lam1 - lam2),
                            residual_over_splitting=float(
                                resid/max(lam1 - lam2, 1e-16))))
            if verbose:
                print(f'  q={q} n={n:>4}: ||P e||^2 = {w:.6f}, '
                      f'n(1-||Pe||^2) = {n*(1-w):.5f} vs kappa_q = {kq:.5f} '
                      f'(ratio {n*(1-w)/kq:.4f}) | max|P - bb^T - tt^T| '
                      f'{resid:.2e} | pair splitting {lam1-lam2:.2e}')
            # The Dirichlet bulk member is the cluster's second direction only
            # up to the pair's own splitting: killing the trap shifts the
            # eigenvalue by O(lambda_1 - lambda_2), so the residual is bounded
            # BY THE SPLITTING and not by machine epsilon.  Asserting a fixed
            # 1e-9 here fails at n = 32, q = 2 -- where the splitting is
            # 3.1e-8 -- and passes at every larger n for the wrong reason.
            assert resid < max(1e-12, 10.0*(lam1 - lam2)), \
                'the cluster is not spanned by the trap and the Dirichlet bulk'
    return out


def stage_pointwise(ns=(32, 64, 128, 256), qs=(2, 3, 4, 5), verbose=True):
    """ POINTWISE, never `L^2` (`PATTERN.md` 0.3, 2.5b): the form against the
    exact bulk member, over the whole live label range **including the extremal
    live shell `|a| = n-2`**, and whether the deviation falls like `1/n`.

    Quoted on `|y - ybar| >= 0.1` because a relative residual is meaningless at
    the node; the value at `|a| = 0` and at `|a| = n-2` is reported separately
    and has no such exclusion.  Both ablations run beside the form. """
    out = []
    for q in qs:
        yb = 1.0/(q*q)
        for n in ns:
            lam, v, lp, mm = exact_bulk(n, q)
            h = np.arange(n - 1).astype(float)
            far = np.abs(h/n - yb) >= 0.1
            rec = dict(n=n, q=q, lambda_bulk=lam, mismatch=mm)
            for name, fn in (('form', G_bulk),
                             ('ablation_continuum', G_continuum),
                             ('ablation_untilted', G_untilted)):
                u = fn(n, h, q)
                d = np.abs(v/u - 1.0)
                rec[f'{name}_max_dev_far'] = float(d[far].max())
                rec[f'{name}_n_times_dev'] = float(d[far].max()*n)
                rec[f'{name}_dev_all_zeros'] = float(d[0])
                rec[f'{name}_dev_extremal_live'] = float(d[-1])
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>4}: FORM max rel dev '
                      f'{rec["form_max_dev_far"]:.3e} (n x '
                      f'{rec["form_n_times_dev"]:6.2f}), at |a|=0 '
                      f'{rec["form_dev_all_zeros"]:.2e}, at |a|=n-2 '
                      f'{rec["form_dev_extremal_live"]:.2e}  |  CONTINUUM '
                      f'{rec["ablation_continuum_max_dev_far"]:.3e} (at |a|=n-2 '
                      f'{rec["ablation_continuum_dev_extremal_live"]:.3f})  |  '
                      f'UNTILTED {rec["ablation_untilted_max_dev_far"]:.3e}'
                      f'  | shoot mismatch {mm:.1e}')
    return out


def stage_equation(ns=(32, 64, 128, 256), qs=(2, 3, 4, 5), verbose=True):
    """ The eigenvalue equation COMPONENTWISE for the form, against the exact
    `lambda`, and the same for both ablations.

    `PATTERN.md` 2.5b: tabulate `n x deviation`, not the deviation -- the
    equation is tested at the order the eigenvalue lives at, `1 - lambda =
    O(1/n)`.  Flat `n x` passes; stalling points at a fast coordinate; growing
    condemns the profile.  The form's boundary value is `u(n-1) = 0`, the
    Dirichlet condition that separates it from the trap. """
    out = []
    for q in qs:
        yb = 1.0/(q*q)
        for n in ns:
            h, up, dn, lp = rates(n, q)
            lam, phi, _ = dirichlet_bulk(n, q)
            far = np.abs(h/n - yb) >= 0.1
            far[-1] = False                    # h = n-1 is the trap, not bulk
            rec = dict(n=n, q=q, lambda_bulk=lam)
            for name, fn in (('form', G_bulk),
                             ('ablation_continuum', G_continuum),
                             ('ablation_untilted', G_untilted)):
                u = np.zeros(n)
                u[:n - 1] = fn(n, h[:n - 1], q)
                nxt = np.concatenate([u[1:], [0.0]])
                prv = np.concatenate([[np.nan], u[:-1]])
                with np.errstate(divide='ignore', invalid='ignore'):
                    rho = (up*(nxt - u)
                           + dn*(np.where(np.isnan(prv), u, prv) - u))/u
                dev = np.abs(rho/(lam - 1.0) - 1.0)
                rec[f'{name}_max_dev'] = float(dev[far].max())
                rec[f'{name}_n_times_dev'] = float(dev[far].max()*n)
                rec[f'{name}_dev_all_zeros'] = float(dev[0])
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>4}: FORM max dev '
                      f'{rec["form_max_dev"]:.3e} (n x '
                      f'{rec["form_n_times_dev"]:6.2f}); CONTINUUM n x '
                      f'{rec["ablation_continuum_n_times_dev"]:8.2f}; '
                      f'UNTILTED n x '
                      f'{rec["ablation_untilted_n_times_dev"]:9.1f}')
    return out


def stage_trap(ns=(16, 32, 64, 128), qs=(2, 3, 4, 5), verbose=True):
    """ The trap member, which needs no approximation at all, and the identity
    that makes the cluster exist.

      * `dn[n-1] = 2 w0/n` exactly, and `2 w0 = theta_1` exactly, at every `q`.
      * `up[n-1] = 0`: the all-ones label is unreachable.
      * `u_trap(a) = 1{|a|=n-1}/sqrt(pi(shell))` -- checked as a unit vector in
        `L^2(pi)` against the production reference masses.
    """
    out = []
    for q in qs:
        w0, w1 = mixed_weights(q)
        for n in ns:
            h, up, dn, lp = rates(n, q)
            esc = float(dn[-1])
            lpp = chains.log_reference_masses(n, 0, q, 'mixed')[:n]
            lpp = lpp - (lpp.max() + np.log(np.exp(lpp - lpp.max()).sum()))
            closed = trap_log_mass(n, q)
            out.append(dict(n=n, q=q,
                            escape_rate=esc, n_times_escape=float(n*esc),
                            theta_1=theta_1(q),
                            escape_over_theta1=float(n*esc/theta_1(q)),
                            up_at_trap=float(up[-1]),
                            log_pi_shell_measured=float(lpp[-1]),
                            log_pi_shell_closed=float(closed),
                            log_pi_shell_diff=float(abs(lpp[-1] - closed))))
            if verbose:
                print(f'  q={q} n={n:>4}: n*dn[n-1] = {n*esc:.12f}, theta_1 = '
                      f'{theta_1(q):.12f}, ratio {n*esc/theta_1(q):.12f} | '
                      f'up[n-1] = {up[-1]:.1e} | log pi(shell) measured '
                      f'{lpp[-1]:.6f} vs closed {closed:.6f}')
            assert abs(n*esc/theta_1(q) - 1.0) < 1e-14, \
                'the trap escape rate is not theta_1/n'
            assert abs(lpp[-1] - closed) < 1e-9, 'trap mass closed form is off'
    return out


def stage_additive_shape(ns=(12, 16, 20, 24), q=2, verbose=True):
    """ What the cluster does to `additive_strong` -- **two thirds of a
    derivation, and the missing third is named rather than fitted around.**

    `additive.py` records `eps_a^mixed(T) = lambda_1^T b(n) (T - T_0(n))` with
    `b` and `T_0` `[F]`, and says deriving them needs this sector's
    eigenvector.  Three things measured here, in order:

      1. **The `r = 2` truncation IS the curve.**  `sum_{i<=2} lambda_i^T
         u_i(a) u_i(b)`, summed in `l1` against `pi`, reproduces
         `additive.mixed_curve` to `1e-4` over the whole fitted window.  So the
         two-mode object above is the whole of this notion at these depths, and
         nothing below the cluster is involved.  (`PATTERN.md` 0.4: an `l1`
         readout has no sign rule, so this had to be measured, not bounded.)

      2. **The on-shell half is exact and closed.**  `b` sits IN the trap shell,
         so the shell's own contribution is `lambda_1^T beta_1^2 + lambda_2^T
         beta_2^2` with `beta_i = <e_{n-1}, u_i> -> 1/sqrt2` -- reproduced to
         `1.0000` at every `n` and `T` below.  That is where the `(lambda_1^T +
         lambda_2^T)/2` half of the shape comes from.

      3. **The off-shell half is the cross term and is NOT yet closed.**  The
         naive prediction `|a_1 beta_1| (lambda_1^T - lambda_2^T) E_pi|u_bulk|
         / sqrt(pi(shell))` -- an exponentially small splitting times an
         exponentially large trap amplitude, which is where the linear `T` and
         the absent constant amplitude come from -- over-predicts by
         `0.81`-`0.92`, and the ratio **moves with `T`**, so it is not a
         constant to absorb.  What is missing is the trap direction's TAIL:
         `t = P e/||P e||` is `e_{n-1}` only to `O(sqrt(kappa_q/n))`, and its
         spill into the bulk shells adds a `(lambda_1^T + lambda_2^T)` piece
         off-shell that partially cancels the cross term inside the `l1`.
         **Not fitted here.**  The next step is that tail, at first order in
         the same perturbation that produced `kappa_q`.

    `E_pi|u_bulk| -> sqrt(2/pi)` is recorded beside it: the bulk profile is
    asymptotically Gaussian under `pi`, so the one integral the cross term
    needs has a closed value.  Checked at `q = 2,3,5`, `n = 16..256`.
    """
    from families.graphs.complete import additive as AD
    out = []
    for n in ns:
        W, h, up, dn, lp = chain_matrix(n, q)
        val, vec = sla.eigh(spectral.symmetrised(W))
        o = np.argsort(val)[::-1]
        val, vec = val[o], vec[:, o]
        Pi = np.exp(lp)
        V = vec/np.sqrt(Pi)[:, None]
        lam1, lam2, b = float(val[1]), float(val[2]), n - 1
        _, phi, _ = dirichlet_bulk(n, q)
        bb = np.zeros(n)
        bb[:n - 1] = phi
        a1, be1 = float(bb @ vec[:, 1]), float(vec[-1, 1])
        a2, be2 = float(bb @ vec[:, 2]), float(vec[-1, 2])
        _, vb, lpb, _ = exact_bulk(n, q)
        E = float((np.exp(lpb)*np.abs(vb)).sum())
        Ts, ea = AD.mixed_curve(n, q)
        rec = dict(n=n, q=q, lambda_1=lam1, lambda_2=lam2,
                   beta_1_sq=be1*be1, beta_2_sq=be2*be2,
                   a1_beta1=a1*be1, a2_beta2=a2*be2,
                   E_pi_abs_u_bulk=E, E_over_gaussian=E/np.sqrt(2/np.pi))
        rr, on, off = [], [], []
        for T in [int(20*n), int(30*n), int(40*n)]:
            if T > Ts[-1]:
                continue
            w = sum(val[i]**T * V[:, i]*V[b, i] for i in (1, 2))*Pi
            pred_r2 = float(np.abs(w).sum())
            rr.append(pred_r2/float(ea[T - 1]))
            pon = lam1**T*be1*be1 + lam2**T*be2*be2
            on.append(float(abs(w[-1])/pon))
            poff = abs(a1*be1)*(lam1**T - lam2**T)*E/np.sqrt(Pi[-1])
            off.append(float(np.abs(w[:-1]).sum()/poff))
        rec.update(rank2_over_exact=rr, on_shell_over_closed=on,
                   off_shell_over_naive_cross=off)
        out.append(rec)
        if verbose:
            print(f'  q={q} n={n:>3}: rank-2 / exact curve '
                  + ' '.join(f'{x:.4f}' for x in rr)
                  + f' | on-shell / closed ' + ' '.join(f'{x:.4f}' for x in on)
                  + f' | off-shell / naive cross '
                  + ' '.join(f'{x:.3f}' for x in off)
                  + f' | E_pi|u_bulk|/sqrt(2/pi) = '
                    f'{rec["E_over_gaussian"]:.4f}')
        assert max(abs(x - 1.0) for x in rr) < 1e-3, \
            'the r=2 truncation is NOT the additive curve at these depths'
        assert max(abs(x - 1.0) for x in on) < 1e-3, \
            'the on-shell half is not the closed form'
    return out


def stage_gaussian_limit(ns=(16, 32, 64, 128, 256), qs=(2, 3, 5),
                         verbose=True):
    """ `E_pi|u_bulk| -> sqrt(2/pi)`: the bulk profile is asymptotically a
    standard Gaussian under `pi`, which is what its `L^2` normalisation buys.
    The one integral `additive_strong`'s cross term needs. """
    out = []
    g = np.sqrt(2.0/np.pi)
    for q in qs:
        for n in ns:
            lam, v, lp, mm = exact_bulk(n, q)
            E = float((np.exp(lp)*np.abs(v)).sum())
            out.append(dict(n=n, q=q, E_pi_abs_u_bulk=E, gaussian=g,
                            ratio=E/g, mismatch=mm))
            if verbose:
                print(f'  q={q} n={n:>4}: E_pi|u_bulk| = {E:.6f} vs '
                      f'sqrt(2/pi) = {g:.6f}  (ratio {E/g:.6f})')
    return out


# ------------------------------- the tunnelling splitting, and b(n) out of it
def c_additive(q):
    """ `lim_n b(n)/sqrt(n)` for `additive_strong`'s mixed shape,
    `eps_a = lambda_1^T b(n) (T - T_0(n))`:

        c_q  =  2 (q^2-1)^{5/2} / (q^2 (q^2+1)) * sqrt(2/pi)

    `1.24378 / 3.20961 / 5.11245 / 6.92763` at `q = 2,3,4,5`.  DERIVED in
    `stage_tunnelling` + `stage_b_derived` from three pieces this file already
    owns and nothing else: `dn[n-1] = 2 w0/n` exactly, `u_bulk(n-2)` from the
    closed form, and `E_pi|u_bulk| -> sqrt(2/pi)`.  No fitted constant.

    **`c_2` is NOT `sqrt(pi/2) = 1.2533`**, which a fit on `n <= 64` suggests to
    `0.2%` and which `stage_b_derived`'s flatness ablation refutes. """
    return 2.0*(q*q - 1.0)**2.5/(q*q*(q*q + 1.0))*np.sqrt(2.0/np.pi)


def bulk_moments(n, q, closed=True):
    """ `(u_bulk(n-2), E_pi|u_bulk|, lambda_bulk, mismatch)` with the bulk
    member normalised to `E_pi u^2 = 1` over the LIVE shells `|a| = 0..n-2`.

    `closed=True` uses `G_bulk` (the closed form, one approximation);
    `closed=False` uses `exact_bulk` -- the Dirichlet eigenvalue plus the
    recurrence, so the mechanism can be checked with no profile approximation
    in it.  The two are the two ablation levels of `stage_b_derived`.

    NOT `dirichlet_bulk`'s eigenvector directly: that is read in the
    symmetrised gauge and its last components are `sqrt(Pi(n-2)) ~ q^-n` below
    the vector norm, i.e. exactly the correctness audit's class 2, and it
    returns plain `0.0` there from `n ~ 64 / 44 / 32 / 24` at `q = 2,3,4,5`.
    `shoot` has no such wall.  The one number this whole derivation reads is
    `u_bulk(n-2)`, so that wall would be the whole answer. """
    h, up, dn, lp = rates(n, q)
    lpb = lp[:n - 1]
    if lpb.min() < np.log(np.finfo(float).tiny) + 5.0:
        raise ValueError(
            f'n={n} q={q}: log Pi reaches {lpb.min():.1f}, at the float64 '
            f'underflow floor -- the l1 lattice sum would silently drop live '
            f'shells (PATTERN.md 0.6 item 2, the third case).  The wall is '
            f'n ~ {int(-np.log(np.finfo(float).tiny)/np.log(q*q-1.0))} at '
            f'this q.')
    P = np.exp(lpb)
    if closed:
        u = G_bulk(n, np.arange(n - 1), q)
        u = u/np.sqrt(float((P*u*u).sum()))
        lam, mm = spectral.weight_chain_gap(n, q, 0), 0.0
    else:
        lam, u, lpb, mm = exact_bulk(n, q)
        P = np.exp(lpb)
    return (float(u[n - 2]), float((P*np.abs(u)).sum()), float(lam),
            float(mm))


def splitting_tunnelling(n, q, closed=True):
    """ `lambda_1 - lambda_2 = 2 sqrt(pi(shell)) dn[n-1] |u_bulk(n-2)|`.

    Two-level tunnelling.  The cluster's two members have EQUAL diagonal
    entries in the effective `2x2` (that is the degeneracy identity at the top
    of this file), so the splitting is twice the off-diagonal

        V = <u_trap, K u_bulk>_pi = sqrt(pi(shell)) (K u_bulk)(n-1)
          = sqrt(pi(shell)) dn[n-1] u_bulk(n-2),

    because `u_bulk` vanishes at the trap shell (Dirichlet) and `up[n-1] = 0`,
    leaving one term.  Asymptotically

        lambda_1 - lambda_2  ->  4 (q^2-1)^3 n q^{-n} / (q^2 (q^2+1)).

    Computed through `exp(0.5 * trap_log_mass)` rather than
    `sqrt(exp(trap_log_mass))`: the mass itself underflows float64 at
    `n ~ 512 (q=2)` while its square root does not. """
    h, up, dn, lp = rates(n, q)
    un2 = bulk_moments(n, q, closed)[0]
    return float(2.0*np.exp(0.5*trap_log_mass(n, q))*dn[-1]*abs(un2))


def b_tunnelling(n, q, closed=True):
    """ `additive_strong`'s slope, DERIVED:

        b(n) = dn[n-1] |u_bulk(n-2)| E_pi|u_bulk| / lambda_1

    The exponentially small splitting and the exponentially large trap
    amplitude `1/sqrt(pi(shell))` cancel EXACTLY -- `b` is the product of an
    `O(1/n)` rate, an `O(n^{3/2})` boundary value and an `O(1)` integral, and
    nothing in it is exponential in `n`.  That cancellation is why `b` is
    measurable to eleven digits at `n = 256` where the splitting it is built
    from is thirty decades under the float64 floor
    (`additive.stage_mixed_conditioning`). """
    h, up, dn, lp = rates(n, q)
    un2, E1, lam, mm = bulk_moments(n, q, closed)
    return float(dn[-1]*abs(un2)*E1/lam)


def stage_tunnelling(qs=(2, 3, 4, 5), verbose=True):
    """ The splitting itself, against `eigh`, on the `n` where `eigh` can still
    see it -- which is a short list and shrinks fast with `q`
    (`stage_basis_wall`).  This is the half of the derivation that does NOT go
    through the `l1` readout, so it is the one that can fail on its own.

    Measured `delta_pred/delta_meas -> 1` like `1 + 1.4/n`:
    `1.075 / 1.049 / 1.035` at `q=2`, `n = 24/32/48`, and the same approach at
    `q = 3,4,5` over their (shorter) ranges. """
    out = []
    LAST = {2: 48, 3: 34, 4: 26, 5: 22}
    for q in qs:
        for n in range(12, LAST[q] + 1, 2):
            lam1, lam2, P, e = cluster_projector(n, q)
            meas = float(lam1 - lam2)/(2.0*lam1)
            pc = splitting_tunnelling(n, q, True)/(2.0*lam1)
            pe = splitting_tunnelling(n, q, False)/(2.0*lam1)
            out.append(dict(n=n, q=q, delta_measured=meas,
                            delta_tunnelling_closed=pc,
                            delta_tunnelling_exact_bulk=pe,
                            ratio_closed=pc/meas, ratio_exact_bulk=pe/meas,
                            n_times_excess=float(n*(pc/meas - 1.0))))
            if verbose:
                print(f'  q={q} n={n:>3}: (lam_1-lam_2)/2lam measured '
                      f'{meas:.5e} | tunnelling {pc:.5e} (closed u_bulk, '
                      f'ratio {pc/meas:.4f}) {pe:.5e} (exact u_bulk, ratio '
                      f'{pe/meas:.4f}) | n(ratio-1) '
                      f'{n*(pc/meas - 1.0):.3f}')
        assert abs(out[-1]['ratio_closed'] - 1.0) < 0.12, \
            (f'q={q}: the two-level tunnelling splitting misses the measured '
             f'one by {out[-1]["ratio_closed"]:.4f} at its largest n')
    return out


B_DERIVED_NS = {2: (24, 32, 48, 64, 96, 128, 192, 256),
                3: (24, 32, 48, 64, 96, 128, 192, 256),
                4: (24, 32, 48, 64, 96, 128, 192, 256),
                5: (24, 32, 48, 64, 96, 128, 160, 192),
                6: (24, 32, 48, 64, 96, 128, 192),
                7: (24, 32, 48, 64, 96, 128)}


def stage_b_derived(ns=None, qs=(2, 3, 4, 5, 6, 7), verbose=True):
    """ `b(n)` DERIVED, against `additive.py`'s fit, in two ablation levels --
    and then the asymptotic constant `c_q`, with the ablation that refutes
    `sqrt(pi/2)`.

    Level 0 (mechanism only, no profile approximation): `b` from the exact
    Dirichlet bulk member.  Level 1: the same with the closed form `G_bulk`
    substituted.  Both come back `1 + O(1/n)` against the fitted `b`, and the
    excess `n(pred/fit - 1)` is flat -- `0.75 -> 0.60` over `n = 64..256` at
    `q = 2`.

    **Level 0 has a wall level 1 does not, and it is `shoot`'s and not the
    mechanism's.**  The recurrence's own mismatch (recorded per row as
    `shoot_mismatch`) degrades with `q` -- see the module docstring -- and by
    `q = 6, n = 192` and `q = 7, n = 128` the level-0 ratio reads `1.029` and
    `1.276` while level 1 reads `0.999` and `1.002`.  Read a level-0 outlier
    against `shoot_mismatch` on the same row before reading it as evidence
    about the tunnelling formula; the assertion below is on level 1 for that
    reason.

    **The period-`q^2` oscillation is reproduced, and that is the sharp part.**
    `b(n)/sqrt(n)` is NOT monotone at `q >= 3`: it carries a modulation of
    relative amplitude `~5%` at `q = 4`, exactly periodic in `n` with period
    `q^2` and locked to `frac(n/q^2)` (`stage_b_oscillation`).  Its mechanism
    is `E_pi|u_bulk|`: `pi` peaks at `|a| = n/q^2`, which is where `u_bulk`'s
    node sits, so the `l1` integrand has a kink at the peak of the measure and
    the lattice sum depends on where the node falls between two integer shells.
    The derived `b` carries the same modulation because it contains the same
    lattice sum, so `pred/fit` stays flat across it.

    THE ASYMPTOTIC CONSTANT, and how it is settled.  Two independent readings,
    and neither is a decimal recognition:

      * `b_derived/sqrt(n) -> c_q` analytically -- `dn[n-1] = 2 w0/n` exactly,
        `|u_bulk(n-2)| -> (q^2-1)^{3/2} n^{3/2}/q^2` from the closed form, and
        `E_pi|u_bulk| -> sqrt(2/pi)` -- with `b_derived/b_fit -> 1` measured at
        **`q = 2..7`**, which is `PATTERN.md` rule 21's *vary `q` before adding
        digits* taken past the three points that decide it.  `q = 6, 7` cost
        nothing and were added precisely because they were not used to build
        the form.
      * the ablation, at `q = 2` only, where it is meaningful:
        `n(1 - b/(c_2 sqrt n))` is **flat at 7.40, 7.28, 7.21, 7.18, 7.17** over
        `n = 24..256`, while the same quantity with `sqrt(pi/2) = 1.2533` in
        place of `c_2 = 1.24378` **drifts 7.52 -> 7.64 -> 8.10 -> 9.07**.  A
        wrong leading constant surfaces as a subleading coefficient that will
        not sit still, and that is the test -- not the `0.8%` between the two
        decimals.

    READ THE FLATNESS WITH ITS GRID.  `n = 24, 32, 48, ... 256` is
    `frac(n/q^2) = 0` at every point for `q = 2` and `q = 4` (periods 4 and 16),
    so those two columns sit at one phase of the modulation above and are flat;
    at `q = 3, 5` the same `n` sample the phase pseudo-randomly and the
    modulation dominates the `1/n` term (`n(1-.)` runs `3.9`-`4.4` at `q = 3`
    and `2.1`-`5.3` at `q = 5`).  That is not a failure of `c_q` -- the
    `b_derived/b_fit` column is `1 + O(1/n)` at every `q` regardless, because
    the derived `b` carries the same modulation.  It is why the flatness
    ablation is quoted at `q = 2` and the derivation at all four. """
    from families.graphs.complete import additive as AD
    out = []
    for q in qs:
        for n in (ns or B_DERIVED_NS[q]):
            b, T0, res, lam = AD.mixed_slope(n, q)
            b1 = b_tunnelling(n, q, True)
            try:
                b0 = b_tunnelling(n, q, False)
                mm = bulk_moments(n, q, False)[3]
            except Exception:                                # pragma: no cover
                b0, mm = float('nan'), float('nan')
            c = c_additive(q)
            r = b/(c*np.sqrt(n))
            rp = b/(np.sqrt(np.pi/2)*np.sqrt(n))
            out.append(dict(
                n=n, q=q, b_fit=b, T_0_fit=T0, fit_residual=res,
                b_derived_closed=b1, b_derived_exact_bulk=b0,
                shoot_mismatch=mm,
                ratio_closed=b1/b, ratio_exact_bulk=b0/b,
                n_times_excess=float(n*(b1/b - 1.0)),
                c_q=c, b_over_c_sqrt_n=float(r),
                n_times_deficit=float(n*(1.0 - r)),
                n_times_deficit_if_sqrt_pi_over_2=float(n*(1.0 - rp))))
            if verbose:
                print(f'  q={q} n={n:>4}: b_fit {b:11.5f} | derived '
                      f'{b1:11.5f} (closed, ratio {b1/b:.5f}) '
                      f'{b0:11.5f} (exact bulk, ratio {b0/b:.5f}) | '
                      f'b/(c_q sqrt n) {r:.5f}, n(1-.) {n*(1-r):6.3f}'
                      + (f' | with sqrt(pi/2) in place of c_2: '
                         f'{n*(1-rp):6.3f}' if q == 2 else ''))
        big = [r for r in out if r['q'] == q and r['n'] >= 96]
        assert max(abs(r['ratio_closed'] - 1.0) for r in big) < 2e-2, \
            f'q={q}: the derived b misses the fitted b by more than 2% at n>=96'
    return out


def stage_b_oscillation(q=4, lo=30, hi=72, verbose=True):
    """ `b(n)/sqrt(n)` is periodic in `n` with period `q^2`, not monotone.

    Measured at `q = 4` over `n = 30..72`: a clean `5%` peak-to-trough
    modulation whose phase is `frac(n/q^2)` -- maximum at `frac = 1/2`, minimum
    at `frac ~ 7/8`, and the `a + bT` fit's own residual rises from `1e-11` to
    `1e-3` in the band `frac in [0.75, 0.92]`, where a shell crosses `u_bulk`'s
    node inside the fitted window.

    WHY THIS MATTERS BEYOND BEING A CURIOSITY: `n = 16, 20, ..., 64` is
    `frac = 0` at `q = 2` (period 4) at every point, so a fit taken on that
    grid samples ONE PHASE of the modulation and reads its amplitude into the
    constant.  At `q = 4, 5` the same grid samples the phase pseudo-randomly
    and a `sqrt(n)(c + d/n)` fit on it has no valid residual.  The derived
    `b` (`stage_b_derived`) carries the modulation, so the ratio to it is flat
    where a smooth model is not. """
    from families.graphs.complete import additive as AD
    out = []
    for n in range(lo, hi + 1):
        b, T0, res, lam = AD.mixed_slope(n, q)
        out.append(dict(n=n, q=q, b_over_sqrt_n=float(b/np.sqrt(n)),
                        frac_n_over_q2=float((n/(q*q)) % 1.0),
                        fit_residual=res,
                        ratio_to_derived=float(b_tunnelling(n, q, True)/b)))
        if verbose:
            print(f'  q={q} n={n:>3}: b/sqrt(n) = {b/np.sqrt(n):8.5f}  '
                  f'frac(n/q^2) = {(n/(q*q)) % 1.0:5.3f}  fit res {res:8.1e}'
                  f'  derived/fit {out[-1]["ratio_to_derived"]:.5f}')
    v = np.array([r['b_over_sqrt_n'] for r in out])
    span = float(v.max()/v.min() - 1.0)
    assert span > 2e-2, \
        ('the q=4 modulation of b/sqrt(n) has vanished; the phase claim below '
         'was measured at 5% peak-to-trough')
    return out


def stage_basis_wall(qs=(2, 3, 4, 5),
                    ns=(16, 24, 32, 40, 48, 56, 64, 80), verbose=True):
    """ WHERE THE PAIR'S BASIS STOPS BEING DETERMINED, per `q`, measured rather
    than remembered.

    Two different `n` are in play and they are eight decades apart, which is why
    this is a stage and not a sentence:
      * the splitting `lambda_1 - lambda_2`, which is `Theta(q^-n)`;
      * the `n` at which `eps_mach/split` reaches `O(1)` -- above it `eigh`
        returns an ARBITRARY orthonormal basis of the plane and any per-mode
        number is a property of the solver.

    The projector is unaffected throughout: it is conditioned by `g_out`
    (`theta_1/n` here), not by this.  `stage_projector` records its residual
    beside the splitting for exactly that comparison. """
    out = []
    eps = float(np.finfo(float).eps)
    for q in qs:
        for n in ns:
            lam1, lam2, P, e = cluster_projector(n, q)
            d = float(lam1 - lam2)
            rot = eps/d if d > 0 else np.inf
            out.append(dict(n=n, q=q, splitting=d,
                            g_in=float(1.0 - lam2/lam1),
                            eigh_rotation=float(rot),
                            basis_determined=bool(rot < 1e-2)))
            if verbose:
                print(f'  q={q} n={n:>3}: lam_1-lam_2 = {d:.4e}  '
                      f'(1-lam_2/lam_1 = {1-lam2/lam1:.4e})  '
                      f'eigh rotation eps/split = {rot:.1e}  '
                      + ('basis DETERMINED' if rot < 1e-2 else
                         'basis ARBITRARY'))
    return out


def stage_trap_equation(ns=(32, 64, 128, 256), qs=(2, 3, 4, 5), verbose=True):
    """ 2.5b's componentwise check FOR THE TRAP MEMBER, which the pointwise and
    equation stages above cannot carry (they are about a profile, and this
    member is a single shell).

    Two exact statements and one scaling:

      * the Rayleigh quotient of `e_{n-1}` in the symmetrised gauge is
        `1 - theta_1/n` **exactly** -- `S[n-1,n-1] = 1 - up[n-1] - dn[n-1]` with
        `up[n-1] = 0` and `dn[n-1] = 2 w0/n = theta_1/n`.  Measured difference
        `0.0e+00` at every `(n, q)` below.
      * the residual is `||S e - rho e|| = sqrt(up[n-2] dn[n-1])` exactly, its
        only off-diagonal neighbour.  For a real symmetric `S` that residual is
        a CERTIFICATE (`README.md` result 1's argument): a true eigenvalue lies
        within it of `rho`.
      * `n^{3/2} x residual` is FLAT -- `0.98 / 0.80 / 0.53` at `q = 2, 3, 5` --
        so the residual is `Theta(n^-3/2)` and the trap's angle to the cluster
        plane is `residual/(gap to the next level) = Theta(n^-1/2)`.  That is
        the same `sqrt(kappa_q/n)` the projector stage measures from the other
        side: `1/(theta_1 sqrt n) = 0.833/sqrt n` against
        `sqrt(2 w1/w0)/sqrt n = 0.816/sqrt n` at `q = 2`.

    So `u_trap` is NOT an exact eigenvector of anything -- it is an exact basis
    vector of the cluster plane to `O(n^-1/2)`, with a certified rate.  Said
    plainly because the two are different claims and only the second is true.

    AND THE CONSTANT IN THAT RATE IS `kappa_q`, measured from the other side.
    `sqrt(n) x angle` comes back `0.818 / 0.501 / 0.366 / 0.289` at
    `q = 2,3,4,5` against `sqrt(kappa_q) = sqrt(2/(q^2-1))
    = 0.8165 / 0.500 / 0.3651 / 0.2887`.  `stage_projector` measures the same
    number as `1 - ||P e||^2 = kappa_q/n` from inside the cluster; this stage
    gets it from a residual norm, with no eigenvector solve in it at all.  Two
    independent routes to one constant, which is what a recognised decimal
    could never have.
    """
    out = []
    for q in qs:
        for n in ns:
            W, h, up, dn, lp = chain_matrix(n, q)
            S = spectral.symmetrised(W)
            e = np.zeros(n)
            e[-1] = 1.0
            rho = float(e @ S @ e)
            res = float(np.linalg.norm(S @ e - rho*e))
            pred_rho = 1.0 - theta_1(q)/n
            pred_res = float(np.sqrt(up[-2]*dn[-1]))
            out.append(dict(n=n, q=q, rayleigh=rho, rayleigh_closed=pred_rho,
                            rayleigh_diff=float(abs(rho - pred_rho)),
                            residual=res, residual_closed=pred_res,
                            n32_times_residual=float(res*n**1.5),
                            angle_to_plane=float(res/(theta_1(q)/n)),
                            sqrt_n_times_angle=float(
                                res/(theta_1(q)/n)*np.sqrt(n))))
            if verbose:
                print(f'  q={q} n={n:>4}: Rayleigh {rho:.12f} vs '
                      f'1-theta_1/n {pred_rho:.12f} (diff '
                      f'{abs(rho-pred_rho):.1e}) | residual {res:.4e} vs '
                      f'sqrt(up dn) {pred_res:.4e} | n^1.5 x res '
                      f'{res*n**1.5:.4f} | sqrt(n) x angle '
                      f'{res/(theta_1(q)/n)*np.sqrt(n):.4f}')
            assert abs(rho - pred_rho) < 1e-14, \
                'the trap Rayleigh quotient is not 1 - theta_1/n'
            assert abs(res/pred_res - 1.0) < 1e-12, \
                'the trap residual is not its single off-diagonal neighbour'
    return out


def stage_spectral_coincidence(ns=(8, 10, 12, 16, 20), qs=(2, 3),
                               verbose=True):
    """ An exact structural fact this step turned up, recorded as a
    measurement and NOT used for anything.

    `README.md` result 3 and `PATTERN.md` 0.3's four-cases table record that
    `lambda_1(mixed) = lambda_1(same, even)` and `lambda_2(mixed) =
    lambda_1(same, odd)` exactly.  That is the top of a **whole-spectrum**
    coincidence:

        spec(mixed weight chain, |a| <= n-1)  u  {1}
              =  spec(same-sign even block)  u  spec(same-sign odd block)

    -- `n` values against `n+1`, differing by exactly the second copy of the
    Haar eigenvalue `1`.  Measured to `<= 5.6e-16` at `q = 2, 3`, `n = 8..20`.

    **WHAT IT DOES NOT LICENSE, said here because this is precisely where a
    transplant would happen.**  Equal eigenvalues are not equal eigenvectors.
    The two sectors' chains carry different reference measures, different node
    positions (`ybar = q^-2` against `(q-1)/2q`, which COINCIDE at `q = 2` and
    nowhere else) and, in this sector, a trap the other does not have.  Every
    eigenvector above is computed in the mixed sector.  No intertwiner is
    exhibited here and the coincidence is unexplained: the trap-plus-bulk
    mechanism accounts for the mixed spectrum being doubly degenerate, not for
    the doubled values being the two same-sign blocks\' ladders.  Open.
    """
    from families.graphs.complete import eigenvector as ss
    out = []
    for q in qs:
        for n in ns:
            W = chain_matrix(n, q)[0]
            m = np.sort(sla.eigh(spectral.symmetrised(W),
                                 eigvals_only=True))[::-1]
            u = np.sort(np.concatenate([ss.block_eigenvalues(n, q, 0, k=n),
                                        ss.block_eigenvalues(n, q, 1, k=n)]))
            d = float(np.abs(m[:, None] - u[None, :]).min(axis=1).max())
            out.append(dict(n=n, q=q, mixed_values=int(m.size),
                            same_sign_union=int(u.size),
                            max_distance_of_a_mixed_value=d))
            if verbose:
                print(f'  q={q} n={n:>3}: {m.size} mixed values, '
                      f'{u.size} in the same-sign union (one extra copy of '
                      f'lambda_0 = 1); worst mixed-to-nearest {d:.1e}')
            assert d < 1e-13, 'the whole-spectrum coincidence does not hold'
    return out


def stage_same_sign_comparison(verbose=True):
    """ A REPORT, not an input: the two sectors' 2.5b forms side by side.

    `PATTERN.md` 2.5 forbids transporting the same-sign eigenvector into the
    mixed sector, and nothing above does.  What is worth recording is that the
    two independently-derived forms are the same shape -- degree-1 Krawtchouk
    times a Moebius tilt -- with different parameters, and that the pole moves
    onto the label range in the mixed sector, which is the entire difference. """
    from families.graphs.complete import eigenvector as ss
    out = []
    for q in (2, 3, 4, 5):
        s = (q - 1.0)/(q + 1.0)
        out.append(dict(q=q,
                        same_ybar=float(ss.ybar(q)), mixed_ybar=1.0/(q*q),
                        same_theta_1=float(ss.theta_1(q)),
                        mixed_theta_1=theta_1(q),
                        same_tilt_pole=float(-s/(1.0 - s)),
                        mixed_tilt_pole=1.0,
                        same_amplitude_at_all_zeros=float(ss.G(0.0, q)**2),
                        mixed_profile_at_all_zeros=float(
                            (np.sqrt(q*q - 1.0)/(q*q))**2)))
        if verbose:
            r = out[-1]
            print(f'  q={q}: ybar {r["same_ybar"]:.4f} (same) vs '
                  f'{r["mixed_ybar"]:.4f} (mixed) | theta_1 '
                  f'{r["same_theta_1"]:.6f} vs {r["mixed_theta_1"]:.6f} | '
                  f'tilt pole at y = {r["same_tilt_pole"]:+.3f} vs '
                  f'{r["mixed_tilt_pole"]:+.3f}')
    return out


def predict(ns, qs):
    """ Every stage.  All the dense solves are on `n`-state or `(n-1)`-state
    tridiagonals plus two `2^n` kernels at `n = 6, 8`. """
    eigh = 1.2e-10
    ge = 1.4e-9
    t = sum(2*(ge*(1 << n)**3) for n in (6, 8))
    t += sum(3*eigh*n**3 for n in (6, 9, 12, 24))
    t += sum(len(qs)*4*eigh*n**3 for n in ns)
    t += sum(2*eigh*n**3 for n in (64, 128, 256))
    # stage_tunnelling / stage_b_derived / stage_b_oscillation: the last two
    # refit `additive.mixed_curve`, which is ~25n depth-steps on a 2n-state
    # sparse chain.  Measured rate ~3e7 state-depths/s (additive.py's loop).
    t += sum(4*eigh*n**3 for n in range(12, 50, 2))
    t += sum(2*50*n*2*n/3e7 for q in (2, 3, 4, 5)
             for n in B_DERIVED_NS[q])
    t += sum(50*n*2*n/3e7 for n in range(30, 73))
    return dict(seconds=t + 2.0,
                detail=f'label gate ~{sum(2*ge*(1 << n)**3 for n in (6,8)):.1f} s, '
                       f'the rest is tridiagonal solves at n <= {max(ns)}')


def main():
    t0 = time.time()
    ns = [int(x) for x in (sys.argv[1:] or ['32', '64', '128', '256'])]
    qs = (2, 3, 4, 5)
    est = predict(ns, qs)
    print(f'PREDICT (every stage): {est["detail"]}\n'
          f'  total ~{est["seconds"]:.0f} s against the 120 s cap '
          f'(module cap {cap.CAP_SECONDS:.0f} s)')
    with cap.capped():
        print('\nTOOTH 0: the analytic mixed chain IS the production chain')
        gate = stage_chain_gate()
        print('\nTOOTH 1: it is the dominant eigenvector ON LABELS, and the '
              'pair is in the trivial isotypic')
        lab = stage_label_gate()
        print('\nthe ladder: every level of the mixed top is doubly degenerate')
        lad = stage_ladder(qs=(2, 3))
        print('\nthe cluster projector: trap weight, and kappa_q out of it')
        proj = stage_projector(ns, qs)
        print('\nPOINTWISE: the bulk member against the form, to |a| = n-2')
        pw = stage_pointwise(ns, qs)
        print('\nthe eigenvalue equation, componentwise')
        eq = stage_equation(ns, qs)
        print('\nthe trap member, and the identity that makes the cluster')
        tr = stage_trap(qs=qs)
        print('\nthe trap member against the eigenvalue equation')
        te = stage_trap_equation(qs=qs)
        print('\nwhere the PAIR BASIS stops being determined, per q')
        bw = stage_basis_wall()
        print('\nE_pi|u_bulk| -> sqrt(2/pi)')
        gl = stage_gaussian_limit()
        print('\nwhat the cluster does to additive_strong (two thirds of it)')
        ad = stage_additive_shape()
        print('\nthe TUNNELLING SPLITTING, against eigh where eigh can see it')
        tu = stage_tunnelling()
        print('\nb(n) DERIVED, two ablation levels, and the constant c_q')
        bd = stage_b_derived()
        print('\nb(n)/sqrt(n) is periodic in n with period q^2 -- q = 4')
        bo = stage_b_oscillation()
        print('\nan exact whole-spectrum coincidence, recorded not used')
        sc = stage_spectral_coincidence()
        print('\nreport only: the two sectors side by side')
        cmp_ = stage_same_sign_comparison()
    rec = dict(family='graphs/complete', sector='mixed',
               notion='dominant_eigenspace',
               generated_by='families/graphs/complete/mixed_eigenvector.py',
               route='mixed weight chain (h=0), Dirichlet bulk + trap shell',
               status='[D] form, [V] every number below',
               cost_seconds=round(time.time() - t0, 2),
               predicted_seconds=round(est['seconds'], 2),
               chain_gate=gate, label_gate=lab, ladder=lad, projector=proj,
               pointwise=pw, equation=eq, trap=tr, trap_equation=te,
               basis_wall=bw, gaussian_limit=gl,
               additive_shape=ad, tunnelling=tu, b_derived=bd,
               b_oscillation=bo,
               c_additive={q: c_additive(q) for q in (2, 3, 4, 5)},
               spectral_coincidence=sc,
               sector_comparison=cmp_)
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, 'reference'), exist_ok=True)
    path = os.path.join(here, 'reference', 'mixed_eigenvector.json')
    with open(path, 'w') as f:
        json.dump(rec, f, indent=1)
    print(f'\nwrote {path}  ({rec["cost_seconds"]} s)')


if __name__ == '__main__':
    main()
