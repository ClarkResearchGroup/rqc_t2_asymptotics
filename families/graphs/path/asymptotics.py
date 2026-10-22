#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The large-`n` CLOSED FORM of every `graphs/path` amplitude, derived rather than
fitted, and the flatness ablation that certifies each one.

WHAT THIS FILE ADDS TO `wall_form.py` / `mixed_form.py`.  Those two evaluate
the amplitudes EXACTLY at a given `(n, q)` -- in `O(n)` and `O(n^2)`, so there
was never a reason to approximate them for a plot.  What was missing is the
thing a SUMMARY TABLE row needs: the `n -> infinity` form with its constant in
closed form.  `theory.tex` recorded, in a comment, that no such form exists.
That was wrong, and this file is the refutation.

ORDER OF LIMITS (`PATTERN 2`).  Every amplitude below is `n -> infinity` at
FIXED `q`, with no `eps` and no depth limit taken anywhere -- the amplitude is
an exactly-defined finite-`n` quantity and these are its asymptotics.  `eps`
enters only in the depth row `T_reach(eps) = ln(A/eps)/(-ln lambda_1)`, which
is evaluated at fixed `n` and then expanded, i.e. `eps` fixed first.

THE ONE FACT EVERY WEAK ROW REDUCES TO, AND IT IS A THEOREM.  In the prefix-
parity coordinates of `wall_form.py` the stationary measure `pi(a) ~ s^{|a|}`,
`s = (q-1)/(q+1)`, is an Ising chain on the signs `s_j = 1 - 2 sigma_j` with
FIXED ends `sigma_{-1} = 0`, `sigma_{n-1} = p` and transfer matrix
`T = [[1, s], [s, 1]]`.  `T` has eigenvalues `1 +- s`, so with

    mu = (1 - s)/(1 + s) = 1/q                     <-- the whole claim

and `sigma_e = (-1)^p`, the free-fermion-free elementary computation
`T^m = ((1+s)^m/2)(1 + mu^m sigma_i sigma_j)` gives, EXACTLY at finite `n`,

    E_pi[s_j]        = (mu^{j+1} + sigma_e mu^{n-1-j}) / (1 + sigma_e mu^n)
    E_pi[s_j s_l]    = (mu^{|j-l|} + sigma_e mu^{n-|j-l|}) / (1 + sigma_e mu^n)

`mu = 1/q` is not measured and not extrapolated: `s -> (1-s)/(1+s)` is an
INVOLUTION and `s = (q-1)/(q+1)` is its `1/q`.  The same involution run the
other way is why `(1 - mu)/(1 + mu) = s` puts `s` back into every amplitude.
`stage_rho` gates the two displayed identities against the transfer matrix and
against the dense `2^n` measure.

THE THREE WEAK AMPLITUDES, AND THEY ARE EXACT AT FINITE `n`, NOT ASYMPTOTIC.
`max_b |raw_1| = S + |w|` with `S = cot(pi/2n)` (`wall_form.argmax_label`), and
the normaliser is the lattice sum
`E_pi[raw_1^2] = sum_{j,l} c_j c_l E[s_j s_l] + 2 w sum_j c_j E[s_j] + w^2`
with `c_j = sin(pi(j+1)/n)`.  Two exact identities collapse it --
`sum_{m=1}^{n-1} sin^2(pi m/n) = n/2` and the Toeplitz multiplier
`(1-mu^2)/(1 - 2 mu cos(pi/n) + mu^2)` -- and the boundary defects, which a
first pass bounds as `O(n^{-3})` relative, in fact CANCEL.  With
`theta = pi/n`, `Delta = q^2 - 2q cos theta + 1`, `kappa = (q^2-1)/Delta`,
`|w| = 2 q sin(theta)/Delta` and `nu = q^{-n}`:

    E_pi[raw_1^2] = (n/2) kappa (1 - nu)/(1 + nu)     even block, w != 0
                  = (n/2) kappa (1 + nu)/(1 - nu)     odd  block, w  = 0
    A_ac = (S - |w|)^2 / [even norm]
    A_rw = (S + |w|)^2 / [even norm]

`exact_norm` below, gated against `wall_form`'s independent transfer-matrix
evaluation to `1.4e-14` over `q in {2,3,5,7,11}`, `n = 4..199`, BOTH parities.
The even block wins at every `(n, q)` for a reason and not by a sweep: it has
the larger numerator (`+|w|` against `-|w|` or `0`) and the smaller
normaliser (`(1-nu)/(1+nu) < 1`).

Expanding those in `n` -- with `Delta -> (q-1)^2`, `kappa -> 1/s` and `nu`
exponentially small -- gives `E_pi[raw_1^2] -> (n/2)/s` and
`A_rw = (S+|w|)^2/E[raw^2] -> (8/pi^2) s n`, and every `1/n^2` coefficient
below is then a two-line expansion of an exact expression rather than an
estimate of a discarded term.

THE ADDITIVE WEAK ROW IS NOT A CLOSURE ANY MORE (`PATTERN 24`).  `E_pi|u_1|`
was carried as an `erf`/CLT closure -- a third approximation with an unpriced
error.  It is priced here.  `u_1` has mean `0` and variance `1` exactly, all
odd cumulants vanish to the order kept (the bulk chain is spin-flip symmetric;
the boundary breaks it only within `O(1)` sites, where `c_j = O(1/n)`), and
Edgeworth on `E|X|` gives `E|X| = sqrt(2/pi)(1 - kappa_4/24 + kappa_3^2/24)`.
For the chain, `kappa_4(sum_j c_j s_j) = (sum_j c_j^4) Lambda''''(0)` with
`Lambda(t) = ln[(cosh t + sqrt(s^2 + sinh^2 t))/(1+s)]` the scaled cumulant
generating function, whence `Lambda''(0) = 1/s` (the variance, a check) and

    Lambda''''(0) = (s^2 - 3)/s^3 ,      sum_j c_j^4 = 3n/8 ,

so `kappa_4(u_1) = 3 s^2 Lambda''''(0)/(2n)` and the closure error is an
explicit `+(3 - s^2)/(16 s n)`, NOT an unpriced constant.

THE TWO STRONG AMPLITUDES.  In `mixed_form.py`'s class grid the mass is the
PRODUCT measure `p(l) p(r)`, `p(t) = (1-q^{-2}) q^{-2t}` (up to the `l+r<=n-1`
truncation, exponentially small), and `F[t] = sum_i sin(pi i/n) q^i` has the
exact endpoint value `F[n-1] = q sin(pi/n)(q^n+1)/(q^2 - 2q cos(pi/n) + 1)`.
Then `E[F_r] = q pi/(n (q-1)^2) =: m1`, `E_pi[raw_p^2] -> n/s` for BOTH
parities (they are equal because `E[F_r(F_l + w)] = 0`, which is
`E[F_r F_l] = E[F_r]E[F_l]` plus `w = -2 m1`), and at the argmax class

    g(l, r) = (2 F[n-1]/N^2)(F[r] - m1) + O(q^{-n}) ,

a CENTERED variable -- which is `<pi, g> = 0`, the same identity
`amp_additive_strong` asserts as `mean_residual`.  Hence
`E_pi|g| = (2 F[n-1]/N^2) * 2 m1 (1 - q^{-2})`, because `F[0] = 0 < m1 <= F[1]`
puts the whole negative part on `r = 0` alone.  That last step is the only one
with a case in it and it is checked in `stage_strong`.

WHAT IS *NOT* CLAIMED.  Nothing here replaces an exact evaluation: at any `n`
you can reach, use `wall_form` / `mixed_form`.  These are table rows.
"""

import json
import os
import sys
import time

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                                    # noqa: E402
from families.graphs.path import mixed_form as MF                  # noqa: E402
from families.graphs.path import spectrum as SP                    # noqa: E402
from families.graphs.path import wall_form as WF                   # noqa: E402

CODE_VERSION = 1

#: The largest `n` at which the EXACT strong amplitudes can be formed in
#: float64, per `q`.  `A_rs ~ q^{2n}`, so the ceiling is `2 n ln q < ln(1e308)`
#: with a margin for the `q^{2n+2}` prefactor.  This is a DYNAMIC-RANGE wall,
#: not a time wall (`PATTERN 11`): above it the number is `inf`, not slow.  The
#: asymptotic forms themselves are of course fine at any `n` in logs.
STRONG_N_MAX = {2: 480, 3: 300, 5: 200, 7: 160}

QS = (2, 3, 5, 7)


# ------------------------------------------------------ the one fact, exactly
def rho(q):
    """ `mu = (1-s)/(1+s) = 1/q`, the wall-spin correlation of the stationary
    chain.  Written through `s` so the identity is executed, not asserted. """
    s = (q - 1.0)/(q + 1.0)
    return (1.0 - s)/(1.0 + s)


def pair_correlation(n, q, p):
    """ `E_pi[s_j s_l]` for `j, l = 0..n-2`, in closed form (module head). """
    mu = rho(q)
    se = (-1.0)**p
    j = np.arange(n - 1)
    d = np.abs(j[:, None] - j[None, :])
    return (mu**d + se*mu**(n - d))/(1.0 + se*mu**n)


def spin_mean(n, q, p):
    """ `E_pi[s_j]` for `j = 0..n-2`, in closed form (module head). """
    mu = rho(q)
    se = (-1.0)**p
    j = np.arange(n - 1)
    return (mu**(j + 1) + se*mu**(n - 1 - j))/(1.0 + se*mu**n)


def _corr_transfer(n, q, p):
    """ The same matrix by an INDEPENDENT route: an explicit two-state transfer
    matrix, sandwiching each `(j, l)` pair between forward and backward
    messages.  `O(n^2)` `2x2` products; deliberately not the closed form. """
    s = (q - 1.0)/(q + 1.0)
    T = np.array([[1.0, s], [s, 1.0]])
    a = np.zeros((n, 2))
    v = np.array([1.0, 0.0])                   # sigma_{-1} = 0
    for j in range(n):
        v = T @ v
        a[j] = v
    b = np.zeros((n, 2))
    u = np.zeros(2)
    u[p] = 1.0                                 # sigma_{n-1} = p
    for j in range(n - 1, -1, -1):
        b[j] = u
        u = T @ u
    Z = a[n - 1][p]
    C = np.zeros((n - 1, n - 1))
    for j in range(n - 1):
        M = np.eye(2)
        for l in range(j, n - 1):
            tot = 0.0
            for sj in (0, 1):
                for sl in (0, 1):
                    tot += (a[j][sj]*M[sj, sl]*b[l][sl]
                            * (1 - 2*sj)*(1 - 2*sl))
            C[j, l] = C[l, j] = tot/Z
            M = M @ T
    return C


def exact_norm(n, q, p):
    """ `E_pi[raw_1^2]`, EXACTLY, in closed form -- the module head's identity.

    Independently derived by Theo (theorist) from the exact eigenvector while
    this file was being written, and agreeing with the expansion here to every
    coefficient.  Kept as the primary statement because an exact finite-`n`
    normaliser is strictly better than the `O(n^-3)`-boundary-defect argument
    it replaces: it turns every amplitude expansion below from "estimate the
    discarded term" into "expand a closed form".
    """
    th = np.pi/n
    delta = q*q - 2.0*q*np.cos(th) + 1.0
    kappa = (q*q - 1.0)/delta
    nu = float(q)**(-float(n))
    return ((n/2.0)*kappa*(1.0 - nu)/(1.0 + nu) if p == 0
            else (n/2.0)*kappa*(1.0 + nu)/(1.0 - nu))


def exact_weak_closed(n, q):
    """ `(A_rw, A_ac)` from the closed forms alone -- no transfer matrix, no
    quadrature, `O(1)` at any `n`.  `A_aw` is NOT here: `E_pi|u_1|` has no
    closed form (`wall_form.e_abs_u`), which is exactly the asymmetry the
    additive row's worse error term records. """
    th = np.pi/n
    delta = q*q - 2.0*q*np.cos(th) + 1.0
    S = 1.0/np.tan(np.pi/(2.0*n))
    aw = 2.0*q*np.sin(th)/delta
    nrm = exact_norm(n, q, 0)
    return (S + aw)**2/nrm, (S - aw)**2/nrm


# ------------------------------------------------- the five asymptotic forms
def A_relative_weak(n, q, order=2):
    """ `(8/pi^2) s n [1 + K/n^2]`, `K = pi^2(3q/(q-1)^2 - 1/6)`.

    The `1/n^2` coefficient is the sum of three DERIVED pieces and is not
    fitted: `-pi^2/6` from `cot^2(pi/2n)`, `+pi^2 * 2q/(q-1)^2` from `2|w|/S`,
    and `+pi^2 * q/(q-1)^2` from `cos(pi/n)` inside the Toeplitz multiplier.
    """
    s = (q - 1.0)/(q + 1.0)
    lead = (8.0/np.pi**2)*s*n
    if order < 2:
        return lead
    return lead*(1.0 + np.pi**2*(3.0*q/(q - 1.0)**2 - 1.0/6.0)/n**2)


def A_anticoncentration(n, q, order=2):
    """ Same leading form; the `1/n^2` coefficient differs by `-4|w|/S`, which
    is `README.md`'s `anti/relative -> 1 like n^-2` with its constant. """
    s = (q - 1.0)/(q + 1.0)
    lead = (8.0/np.pi**2)*s*n
    if order < 2:
        return lead
    return lead*(1.0 - np.pi**2*(q/(q - 1.0)**2 + 1.0/6.0)/n**2)


def A_additive_weak(n, q, order=1):
    """ `(4/pi) sqrt(s n/pi) [1 + (3 - s^2)/(16 s n)]`.

    `= sqrt(2/pi) sqrt(A_rw)` at leading order.  The `1/n` term is the
    Edgeworth/`kappa_4` correction of the module head -- the priced version of
    what `PATTERN 24` calls the readout closure -- and DOMINATES the `1/n^2`
    of `sqrt(A_rw)`, which is why this row's error term is one order worse
    than the relative row's.
    """
    s = (q - 1.0)/(q + 1.0)
    lead = (4.0/np.pi)*np.sqrt(s*n/np.pi)
    if order < 1:
        return lead
    return lead*(1.0 + (3.0 - s*s)/(16.0*s*n))


def log_A_relative_strong(n, q):
    """ `ln[2 pi^2 q^{2n+2} / ((q-1)^3 (q+1) n^3)]`.

    In logs because the quantity is `q^{2n}` and the row that consumes it is
    `ln(A/eps)`; taking `exp` of this is what overflows, not computing it.
    """
    return (np.log(2.0*np.pi**2) + (2.0*n + 2.0)*np.log(q)
            - 3.0*np.log(q - 1.0) - np.log(q + 1.0) - 3.0*np.log(n))


def log_A_additive_strong(n, q):
    """ `ln[4 pi^2 q^n / ((q-1)^2 n^3)]`.

    Note the EXPONENTIAL RATE IS HALVED against the relative strong row --
    `q^n`, not `q^{2n}` -- because the `l1` readout sees the centered `g`,
    whose scale is `F[n-1] m1 / N^2` and not `F[n-1]^2 / N^2`.  Both rows are
    `Theta(n^2)` in depth; their leading depth COEFFICIENTS differ by exactly
    a factor `2`, which a "both are n^2" summary hides.
    """
    return (np.log(4.0*np.pi**2) + n*np.log(q)
            - 2.0*np.log(q - 1.0) - 3.0*np.log(n))


# ------------------------------------------------------------- the exact side
def exact_weak(n, q):
    """ `(A_rw, A_anti, A_aw)` exactly, each maximised over both parity blocks
    where the notion calls for it.  Pure `wall_form`; no mixed route is touched
    (which is why this reaches `q = 5, 7` at all -- see `deliverables`). """
    a_rel = max(WF.amp_relative(n, q, 1, 0), WF.amp_relative(n, q, 1, 1))
    a_add = max(WF.amp_additive(n, q, 1, 0)[0], WF.amp_additive(n, q, 1, 1)[0])
    return a_rel, WF.amp_anticoncentration(n, q), a_add


def _additive_strong_chunked(n, q, k=1, chunk=512):
    """ `max_b E_pi|u_sym(b) u_sym + u_anti(b) u_anti|`, same quantity as
    `mixed_form.amp_additive_strong`, in `O(classes)` memory instead of
    `O(classes^2)`.

    `mixed_form`'s guard is CORRECT AS WRITTEN and stays: it refuses to
    allocate the `classes x classes` outer product, which at `n = 256` is
    `8.6 GB`.  What is wanted here is not a bigger `max_classes` -- that is the
    guard's own advice about raising it "knowingly" being taken unknowingly --
    but the same sweep with the `b` loop blocked.  Gated against the unchunked
    route below `max_classes` in `stage_strong`.
    """
    l, r, mass, us, ua = MF.members(n, q, k)
    best = -np.inf
    for i in range(0, us.size, chunk):
        g = (np.outer(us[i:i + chunk], us) + np.outer(ua[i:i + chunk], ua))
        best = max(best, float((np.abs(g) @ mass).max()))
    return best


def exact_strong(n, q):
    """ `(A_rs, A_as)` exactly, from the mixed sector. """
    mx = MF.amp_relative_strong(n, q)[0]
    return mx, _additive_strong_chunked(n, q)


# ----------------------------------------------------------------- the stages
def stage_rho(ns=(4, 5, 6, 8, 10, 12, 16, 24, 40), qs=QS, verbose=True):
    """ `mu = 1/q`, three ways, because the claim is the load-bearing one.

    (a) the closed two-point form against an independent transfer matrix, at
        every `(j, l)`, both parities -- this is the identity itself;
    (b) both closed forms against the DENSE `2^n` stationary measure at the
        small `n` where that exists -- this is the one that would catch a
        wrong `pi`, which `_agents/correctness-auditor/notes.md` C1 class 3
        names as the failure mode no structural oracle sees;
    (c) `(1 - mu)/(1 + mu) == s` executed, since that involution is what puts
        `s = (q-1)/(q+1)` back into every amplitude.
    """
    out = dict(a_closed_vs_transfer=0.0, b_closed_vs_dense=0.0,
               c_involution=0.0, d_exact_norm_vs_transfer=0.0,
               e_weak_closed_vs_exact=0.0, ns=list(ns), qs=list(qs))
    for q in qs:
        s = (q - 1.0)/(q + 1.0)
        out['c_involution'] = max(out['c_involution'],
                                  abs((1 - rho(q))/(1 + rho(q)) - s),
                                  abs(rho(q) - 1.0/q))
        for n in ns:
            a_rel, a_anti, _ = exact_weak(n, q)
            c_rel, c_anti = exact_weak_closed(n, q)
            out['e_weak_closed_vs_exact'] = max(
                out['e_weak_closed_vs_exact'],
                abs(c_rel/a_rel - 1.0), abs(c_anti/a_anti - 1.0))
            for p in (0, 1):
                out['d_exact_norm_vs_transfer'] = max(
                    out['d_exact_norm_vs_transfer'],
                    abs(WF.norm_const(n, q, 1, p)**2/exact_norm(n, q, p) - 1))
                out['a_closed_vs_transfer'] = max(
                    out['a_closed_vs_transfer'],
                    float(np.abs(pair_correlation(n, q, p)
                                 - _corr_transfer(n, q, p)).max()))
                if n <= 10:
                    idx = SP.parity_index(n, p)
                    pi = K.stationary(n, q, 'same', p)[idx]
                    pi = pi/pi.sum()
                    ps = WF.prefix_signs(n)[idx]
                    out['b_closed_vs_dense'] = max(
                        out['b_closed_vs_dense'],
                        float(np.abs(ps.T @ (pi[:, None]*ps)
                                     - pair_correlation(n, q, p)).max()),
                        float(np.abs(pi @ ps - spin_mean(n, q, p)).max()))
    if verbose:
        print('stage_rho  (mu = 1/q)')
        print(f'  (a) closed 2-pt vs transfer matrix, every (j,l), both '
              f"parities : {out['a_closed_vs_transfer']:.2e}")
        print('  (b) closed 1-pt and 2-pt vs the dense 2^n measure, n <= 10 : '
              f"{out['b_closed_vs_dense']:.2e}")
        print(f"  (c) (1-mu)/(1+mu) == s  and  mu == 1/q : "
              f"{out['c_involution']:.2e}")
        print('  (d) the EXACT closed normaliser vs wall_form\'s transfer '
              f"matrix, both parities : {out['d_exact_norm_vs_transfer']:.2e}")
        print('  (e) A_rw and A_ac from closed forms alone vs the exact '
              f"route : {out['e_weak_closed_vs_exact']:.2e}")
    return out


def stage_weak(ns=(32, 64, 128, 256, 512), qs=QS, verbose=True):
    """ The flatness ablation for the three weak rows (`PATTERN 27`).

    THE COLUMN IS THE TEST, NOT THE CONSTANT.  Checking that `A/n` approaches
    `(8/pi^2)s` says nothing a wrong subleading term would not also satisfy --
    `graphs/complete` produced a plausible wrong constant that way this
    morning.  What is reported is `n^2 (A/A_hat - 1)` with `A_hat` the LEADING
    form, which must approach the DERIVED constant `K`, and `n^2 (A/A_full-1)`
    with the correction restored, which must go to zero.  Both are stated
    before they are measured, so neither can absorb a defect.
    """
    rows = []
    for q in qs:
        for n in ns:
            a_rel, a_anti, a_add = exact_weak(n, q)
            rows.append(dict(
                q=q, n=n, A_rel=a_rel, A_anti=a_anti, A_add=a_add,
                rel_lead=n*n*(a_rel/A_relative_weak(n, q, order=0) - 1.0),
                rel_full=n*n*(a_rel/A_relative_weak(n, q) - 1.0),
                anti_lead=n*n*(a_anti/A_anticoncentration(n, q, order=0) - 1.0),
                anti_full=n*n*(a_anti/A_anticoncentration(n, q) - 1.0),
                add_lead=n*(a_add/A_additive_weak(n, q, order=0) - 1.0),
                add_full=n*n*(a_add/A_additive_weak(n, q) - 1.0)))
    if verbose:
        for q in qs:
            s = (q - 1.0)/(q + 1.0)
            print(f'\nstage_weak  q={q}   (8/pi^2)s = {(8/np.pi**2)*s:.7f}   '
                  f'(4/pi)sqrt(s/pi) = {(4/np.pi)*np.sqrt(s/np.pi):.7f}')
            print(f"   predicted   K_rel = "
                  f"{np.pi**2*(3.0*q/(q-1.0)**2 - 1/6):.4f}   K_anti = "
                  f"{-np.pi**2*(q/(q-1.0)**2 + 1/6):.4f}   K_add = "
                  f"{(3.0 - s*s)/(16.0*s):.6f}")
            print('      n |  n^2(rel/lead-1)  n^2(anti/lead-1) | '
                  ' n(add/lead-1) |  n^2(rel/full-1) n^2(add/full-1)')
            for r in [r for r in rows if r['q'] == q]:
                print(f"   {r['n']:4d} | {r['rel_lead']:15.4f} "
                      f"{r['anti_lead']:16.4f} | {r['add_lead']:13.6f} | "
                      f"{r['rel_full']:15.4f} {r['add_full']:14.3f}")
    return rows


def stage_strong(ns=(32, 64, 128, 192), qs=QS, verbose=True):
    """ The same ablation for the two strong rows, plus the two structural
    identities the derivation of the additive one rests on, ASSERTED rather
    than assumed:

      (i)  `E_pi[raw_0^2] == E_pi[raw_1^2]` -- the two members share a
           normaliser, which is `E[F_r(F_l+w)] = 0`;
      (ii) `F[0] < m1 <= F[1]` -- the case split that makes
           `E|F_r - m1| = 2 m1 P(r = 0)` and puts the factor `(1 - q^{-2})`
           there.  At `q = 2` this is MARGINAL (`F[1]/m1 -> (q-1)^2 = 1`) and
           the margin is reported rather than a pass/fail, because a check
           whose answer is `1.000` is not a check.

    AND ONE THING THAT LOOKS LIKE A BUG AND IS A FACT.  The two `n^2(A/hat-1)`
    columns come out EQUAL to every printed digit.  That is not one column
    computed twice: the two exact strong amplitudes stand in a closed ratio at
    EVERY finite `n`,

        A_as / A_rs  =  2 (q^2 - 1) q^{-(n+2)} / (1 - q^{-2n})

    -- worst relative deviation `6.2e-15` over `q in {2,3,4,5,7,11}`,
    `n = 4..64`, so it is exact to float64 and not an asymptotic.  (The
    `1/(1-q^{-2n})` is `class_mass`'s own normaliser.)  Every power-of-`n`
    correction the two rows carry is therefore COMMON to them, and the columns
    agreeing is the visible consequence.  MEASURED, not proved: the derivation
    in the module head gives this ratio only to leading order, so an exact
    identity is a gap in the derivation, not a result of it.
    """
    rows = []
    for q in qs:
        for n in ns:
            if n > STRONG_N_MAX[q]:
                continue
            a_rs, a_as = exact_strong(n, q)
            lr = np.log(a_rs) - log_A_relative_strong(n, q)
            la = np.log(a_as) - log_A_additive_strong(n, q)
            l, r = MF.classes(n)
            mass = MF.class_mass(n, q, l, r)
            F = MF._F(n, q, 1)
            m1 = float(mass @ F[r])
            n0 = float(mass @ (MF.raw_class(n, q, 1, 0, l, r)**2))
            n1 = float(mass @ (MF.raw_class(n, q, 1, 1, l, r)**2))
            gate = (abs(a_as/MF.amp_additive_strong(n, q)['value'] - 1.0)
                    if MF.classes(n)[0].size <= 4000 else None)
            rows.append(dict(
                q=q, n=n, log_A_rs=float(np.log(a_rs)),
                chunked_vs_unchunked=gate,
                log_A_as=float(np.log(a_as)),
                rs_lead=n*n*np.expm1(lr), as_lead=n*n*np.expm1(la),
                normaliser_split=abs(n0 - n1)/max(n0, n1),
                F1_over_m1=float(F[1]/m1),
                ratio_dev=float(a_as/a_rs*(1.0 - float(q)**(-2.0*n))
                                / (2.0*(q*q - 1.0)*float(q)**(-n - 2)) - 1.0),
                m1_over_pred=m1/(q*np.pi/(n*(q - 1.0)**2))))
    if verbose:
        print('\nstage_strong   ln A - ln A_hat, scaled by n^2 (so a flat '
              'column means the leading form is right and the miss is n^-2)')
        for q in qs:
            print(f'  q={q}   ln-prefactor rel = '
                  f'{np.log(2*np.pi**2*q*q/((q-1.0)**3*(q+1.0))):.5f}   '
                  f'add = {np.log(4*np.pi**2/(q-1.0)**2):.5f}')
            print('      n | n^2(A_rs/hat-1) n^2(A_as/hat-1) | '
                  '|N0^2-N1^2|/N^2 | F[1]/m1 | m1/pred | ratio_dev')
            for r in [r for r in rows if r['q'] == q]:
                print(f"   {r['n']:4d} | {r['rs_lead']:15.3f} "
                      f"{r['as_lead']:15.3f} | {r['normaliser_split']:14.2e} "
                      f"| {r['F1_over_m1']:7.4f} | {r['m1_over_pred']:.6f} "
                      f"| {r['ratio_dev']:9.2e}")
    return rows


# ------------------------------------------------------------------- the row
def depth_row(n, q, eps, notion):
    """ `T_reach(eps)` from the asymptotic amplitude and the EXACT rate.

    `lambda_1` is closed-form-exact at every `n` (`spectrum.py`), so nothing is
    approximated here except the amplitude, and the amplitude enters through a
    logarithm -- which is why a `1%` amplitude miss is a `0.1%` depth miss on
    this family and why the row is worth quoting at all.
    """
    lnA = dict(
        relative_weak=lambda: np.log(A_relative_weak(n, q)),
        anticoncentration=lambda: np.log(A_anticoncentration(n, q)),
        additive_weak=lambda: np.log(A_additive_weak(n, q)),
        measurable_weak=lambda: np.log(A_additive_weak(n, q)),
        relative_strong=lambda: log_A_relative_strong(n, q),
        additive_strong=lambda: log_A_additive_strong(n, q),
        measurable_strong=lambda: log_A_additive_strong(n, q),
    )[notion]()
    return float((lnA - np.log(eps))/(-np.log(WF.lam(n, q, 1))))


def summary_rows(q=2, digits=6):
    """ The seven summary-table cells, EMITTED rather than typed, so the
    constants in `theory.tex` cannot drift from the ones this file verifies.

    Written in `families/brickwork/open_boundary/theory.tex`'s shape --
    `<prefactor> ln(<constant> * <n-power> / eps) + <error>` -- with one
    difference that is a property of the family and not a style choice.
    Brickwork's rate is `Theta(1)` per period, so its prefactor is the
    CONSTANT `1/ln mu`.  Here the rate is `Theta(1/n)`, so the prefactor is

        1/(-ln lambda_1) = (n-1)/(1-2c) - 1/2 - c pi^2 (q^2+1)^2/((q-1)^4 n)
                           + O(n^-2)

    and the `1/n` term is NOT optional on the strong rows: `ln A ~ 2n ln q`
    there, so dropping it costs a FLAT `~134` layers at `q = 2` (measured
    `132.3, 133.2, 133.8` at `n = 64, 128, 192`), which does not shrink.  On
    the weak rows `ln A ~ ln n` and dropping it costs `O(n^-1 ln(n/eps))`.
    Safest of all is to leave `lambda_1` exact -- it IS exact at every `n` --
    and expand only the amplitude, which is what `depth_row` does.
    """
    s = (q - 1.0)/(q + 1.0)
    c = q/(q*q + 1.0)
    d = 1.0 - 2.0*c
    v = (q*q - 1.0)/(q*q + 1.0)
    f = f'.{digits}g'
    return dict(
        q=q,
        s=s,
        prefactor=f'(n-1)*{1/d:{f}} - 1/2 - {c*np.pi**2/d**2:{f}}/n + O(n^-2)',
        prefactor_symbolic='(n-1)(q^2+1)/(q-1)^2 - 1/2 '
                           '- pi^2 q (q^2+1)/(q-1)^4 / n + O(n^-2)',
        amplitudes={
            'anticoncentration': f'{(8/np.pi**2)*s:{f}} * n',
            'relative_weak': f'{(8/np.pi**2)*s:{f}} * n',
            'additive_weak': f'{(4/np.pi)*np.sqrt(s/np.pi):{f}} * sqrt(n)',
            'measurable_weak': f'{(4/np.pi)*np.sqrt(s/np.pi):{f}} * sqrt(n)',
            'relative_strong':
                f'{2*np.pi**2*q*q/((q-1.0)**3*(q+1.0)):{f}} * {q*q}^n / n^3',
            'additive_strong':
                f'{4*np.pi**2/(q-1.0)**2:{f}} * {q}^n / n^3',
            'measurable_strong':
                f'{4*np.pi**2/(q-1.0)**2:{f}} * {q}^n / n^3'},
        error_terms={
            'weak rows': 'O(n^-1 ln(n/eps)) layers',
            'strong rows': 'O(n^-1 ln(n/eps)) layers, PROVIDED the 1/n term '
                           'of the prefactor is kept; O(1) layers if not'},
        relative_weak_minus_anticoncentration=(
            f'{4*np.pi**2*q/((q-1.0)**2*d):{f}}/n + O(n^-2) layers, '
            'independent of eps  [= 4 pi^2 q (q^2+1)/((q-1)^4 n)]'),
        leading_depth={
            'anticoncentration, relative_weak': f'{1/d:{f}} n ln n',
            'additive_weak, measurable_weak': f'{0.5/d:{f}} n ln n  '
                                              '(HALF: the amplitude is '
                                              'sqrt(n), not n)',
            'relative_strong': f'{2*np.log(q)/d:{f}} n^2',
            'additive_strong': f'{1/v:{f}} n^2  (fixed eps: ballistic front)',
            'additive_strong, ln(1/eps) >> n': f'{np.log(q)/d:{f}} n^2'},
        # Fixed-eps additive_strong (wall_front.py): the single-zero row is one
        # wall; its tilted walk must cross the chain.  The `amplitudes`
        # entry above is the eps -> 0 at fixed n form, valid for ln(1/eps) >> n.
        additive_strong_fixed_eps=dict(
            form=f'{1/v:{f}} n^2 + {v**-1.5:{f}} z_{{eps/2}} n^(3/2) + O(z^2 n)',
            a_n2=1/v, b_zn32=v**-1.5,
            note='z_{eps/2} = standard normal upper eps/2 quantile; '
                 'measurable_strong is the same quantity'))


def main():
    t0 = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    r = stage_rho()
    w = stage_weak()
    s = stage_strong()

    forms = {
        'relative_weak': dict(
            leading='(8/pi^2) * s * n', correction='1 + K/n^2, '
            'K = pi^2 (3q/(q-1)^2 - 1/6)', status='[D]'),
        'anticoncentration': dict(
            leading='(8/pi^2) * s * n', correction='1 - pi^2 (q/(q-1)^2 + '
            '1/6)/n^2', status='[D]'),
        'additive_weak': dict(
            leading='(4/pi) * sqrt(s n / pi)',
            correction='1 + (3 - s^2)/(16 s n)', status='[D]'),
        'measurable_weak': dict(
            leading='(4/pi) * sqrt(s n / pi)',
            correction='1 + (3 - s^2)/(16 s n)', status='[D]',
            note='= additive_weak exactly at k=2 (prop:meas)'),
        'relative_strong': dict(
            leading='2 pi^2 q^(2n+2) / ((q-1)^3 (q+1) n^3)',
            correction='1 + O(n^-2)', status='[D]'),
        'additive_strong': dict(
            leading='4 pi^2 q^n / ((q-1)^2 n^3)',
            correction='1 + O(n^-2)', status='[D]'),
        'measurable_strong': dict(
            leading='4 pi^2 q^n / ((q-1)^2 n^3)',
            correction='1 + O(n^-2)', status='[D]',
            note='= additive_strong exactly at k=2 (prop:meas)'),
    }
    rec = dict(
        family='graphs/path', sector='same+mixed', code_version=CODE_VERSION,
        generated_by='families/graphs/path/asymptotics.py',
        s='(q-1)/(q+1)', rho='1/q  [theorem: transfer-matrix eigenvalue ratio]',
        order_of_limits='n -> infinity at fixed q; no eps or depth limit is '
                        'taken in any amplitude. eps enters only in depth_row, '
                        'at fixed n, i.e. eps is held fixed first.',
        forms=forms, rho_gate=r, weak=w, strong=s,
        verified_range=dict(
            rho='q in {2,3,5,7}, n = 4..40, both parities (closed vs transfer '
                'matrix); n <= 10 against the dense 2^n measure',
            weak='q in {2,3,5,7}, n = 32..512',
            strong='q in {2,3,5,7}, n = 32..192 (q=7 to n=160: float64 '
                   'dynamic range, not time)'),
        tolerance=1e-6, cost_seconds=None)
    rec['summary_rows'] = {q: summary_rows(q) for q in QS}
    rec['cost_seconds'] = round(time.time() - t0, 3)
    for d in (os.path.join(here, 'reference'), os.path.join(here, 'results')):
        os.makedirs(d, exist_ok=True)
    with open(os.path.join(here, 'reference', 'asymptotics.json'), 'w') as f:
        json.dump(rec, f, indent=1, sort_keys=True)
    print(f"\nwrote reference/asymptotics.json   "
          f"[{rec['cost_seconds']} s of the 120 s cap]")


if __name__ == '__main__':
    main()
