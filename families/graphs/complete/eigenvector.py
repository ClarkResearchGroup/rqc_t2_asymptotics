#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` 2.5b for `graphs/complete`: a semi-empirical form for the DOMINANT
EIGENVECTOR itself, as a function on labels, before and independently of any
amplitude.

THE FORM.  Same-sign sector, `y = |a|/n`, `s = (q-1)/(q+1)`,
`ybar = s/(1+s) = (q-1)/(2q)`:

    u_1(a) = sqrt(n) G(y),      G(y) = c * A(y)/B(y),
    A(y) = (1+s) y - s,         B(y) = (1-s) y + s,     c = 2 sqrt(s)/(1+s),

orthonormal in `L^2(pi)` of the label's own parity block.  Equivalently, in the
shape `PATTERN.md` 2.5b's worked instance uses,

    G(y) = [ (y - ybar) / sqrt(ybar(1-ybar)) ]  x  Psi(y),
    Psi(y) = B(ybar)/B(y) = (q^2-1) / (q (2y + q - 1)),        Psi(ybar) = 1,

a degree-1 Krawtchouk mode times a MOEBIUS TILT.  No fitted constant: `c` is
fixed by the `L^2` normalisation (which is a normalisation, not evidence) and
the exponent `1` on `A/B` is fixed by smoothness at the node `y = ybar`.

WHERE IT COMES FROM.  The weight chain is the birth-death chain with
`up_h = r C(n-h,2)/C(n,2)`, `dn_h = p C(h,2)/C(n,2)`, `(p,r) = gate_weights(q)`,
`r = s^2 p`.  Put `u(h) = F(y)`, `lambda = 1 - theta/n`, and expand
`(Wu)(h) - u(h) = (2/n)(up-dn) F'(y) + O(n^-2)` -- THE ONE APPROXIMATION IS THAT
`F` IS SMOOTH ON THE SCALE `1/n`, which the `sqrt(n)` normalisation makes
self-consistent.  Then

    F'/F = theta / (2 D(y)),    D(y) = p y^2 - r (1-y)^2 = p A(y) B(y),

and partial fractions give `F = const * (A/B)^(theta/(4 p s))`.  `D` vanishes at
`y = ybar` -- the drift's equilibrium, which is also where `pi` peaks -- so `F`
must vanish there, and SMOOTHNESS THERE QUANTISES THE EXPONENT to a positive
integer `j`.  Hence, with no eigenvalue put in,

    n (1 - lambda_j)  ->  j * 4 p s  =  j * 2(q^2-1)/(q^2+1),

which is `6/5` at `q = 2` -- the number this family had measured to `n = 8192`
and could not derive.  Evaluating at the extremal label then gives the amplitude
that was fitted as `3(n+2)/4`:

    A(b)/n = u_1(b)^2/n -> G(|b|/n)^2,    A(all-zeros)/n -> c^2 = 1 - q^-2.

THERE IS NO FAST COORDINATE HERE and none is needed.  Contrast `graphs/star`,
where the hub is a degree-`Theta(n)` site that every layer touches: this family's
lumped chain is one-dimensional already, every site has the same degree, and one
layer touches 2 of `n` sites.  So the componentwise check below is expected to
fall like `1/n` rather than to stall, and it does.

TWO ROUTES FOR THE EXACT EIGENVECTOR, BECAUSE ONE OF THEM HAS A TAIL WALL.
`amplitude.dominant_mode` reads `v = phi/sqrt(Pi)` off a dense `eigh` of the
symmetrised block.  `phi` is accurate in `L^2`, i.e. componentwise to ~`1e-16`
ABSOLUTE, while `phi(0) = v(0) sqrt(Pi[0])` is ~`sqrt(2 (3/4)^n) sqrt(n)` at
`q = 2` -- so the all-zeros component is noise beyond `n ~ 300` and the ALL-ONES
component (`Pi[n] ~ 2 (1/4)^n`) beyond `n ~ 50`.  That is `PATTERN.md` 0.6
item 4's eigenvector-tail ceiling, and it bites here at exactly the two labels
this step is about.  So the exact data below comes from `shoot()`: the
three-term recurrence integrated from EACH end toward the peak of `pi` (the
direction in which the spurious solution decays) and matched in the middle,
normalised in logs.  It agrees with the `eigh` route to `<= 4e-8` on every
component where that route is trustworthy, `q = 2,3,4,5`, both parities, and it
reaches `n = 1024`.
"""

import json
import math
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
from shared.kernels import gate_weights                            # noqa: E402
from families.graphs.complete import chains                        # noqa: E402
from families.graphs.complete import spectral                      # noqa: E402


# --------------------------------------------------------------- the form
def ybar(q):
    return (q - 1.0)/(2.0*q)


def theta_1(q):
    """ `lim n(1-lambda_1) = 4 p s = 2(q^2-1)/(q^2+1)`.  Derived, not fitted. """
    return 2.0*(q*q - 1.0)/(q*q + 1.0)


def G(y, q):
    """ The dominant profile.  `u_1(a) = sqrt(n) G(|a|/n)`. """
    s = (q - 1.0)/(q + 1.0)
    c = 2.0*np.sqrt(s)/(1.0 + s)
    return c*((1.0 + s)*y - s)/((1.0 - s)*y + s)


def krawtchouk(y, q):
    """ The ABLATION: the same mode with the tilt dropped, `Psi -> 1`. """
    yb = ybar(q)
    return (y - yb)/np.sqrt(yb*(1.0 - yb))


def amplitude_constant(q):
    """ `A(all-zeros)/n -> G(0)^2 = c^2 = 1 - q^-2`. """
    return 1.0 - 1.0/(q*q)


# ------------------------------------------------------- the exact chain
def block(n, q, parity):
    """ `(h, up, dn, log Pi)` for one same-sign parity block of the weight
    chain, `log Pi` normalised on the block.  Gated against
    `chains.orbit_transition` by `stage_chain_gate`. """
    s = (q - 1.0)/(q + 1.0)
    p, r = gate_weights(q)
    h = np.arange(parity, n + 1, 2).astype(float)
    E = n*(n - 1)/2.0
    up = r*(n - h)*(n - h - 1)/2.0/E
    dn = p*h*(h - 1)/2.0/E
    lp = (gammaln(n + 1) - gammaln(h + 1) - gammaln(n - h + 1)
          + h*np.log(s))
    mx = lp.max()
    lp = lp - (mx + np.log(np.exp(lp - mx).sum()))
    return h, up, dn, lp


def block_matrix(n, q, parity):
    h, up, dn, lp = block(n, q, parity)
    N = h.size
    W = np.zeros((N, N))
    for i in range(N):
        W[i, i] = 1.0 - up[i] - dn[i]
        if i + 1 < N:
            W[i, i + 1] = up[i]
        if i - 1 >= 0:
            W[i, i - 1] = dn[i]
    return W, h, up, dn, lp


def eigh_mode(n, q, parity, j=1):
    """ The `eigh` route: `v = phi/sqrt(Pi)`, in logs, WITH ITS OWN REFUSAL
    BOUND.

    `_agents/correctness-auditor/notes.md` C1 class 2, as validated there on a
    reversible birth-death chain with exactly this shape of `pi`: an eigenvector
    entry `O(n)` nats below the vector's own norm is noise, and
    `rel_bound(i) = 2 eps_mach ||phi|| / |phi_i|` tracks the true relative error
    to a factor `2`-`5`.  Returned as a fourth output so that no caller has to
    remember a per-`q` ceiling.  IT IS A REFUSAL, NOT AN ERROR BAR -- above
    tolerance it means "do not read this entry", and its value there is
    meaningless (the note records it reporting `7.4` where the truth was
    `3.4e17`, because it divides by an entry that is itself noise). """
    W, h, up, dn, lp = block_matrix(n, q, parity)
    vals, vecs = sla.eigh(spectral.symmetrised(W))
    o = np.argsort(vals)[::-1]
    lam = float(vals[o[j]])
    phi = vecs[:, o[j]]
    v = np.sign(phi)*np.exp(np.log(np.abs(phi) + 1e-320) - 0.5*lp)
    bound = 2*np.finfo(float).eps*np.linalg.norm(phi)/np.abs(phi)
    return lam, v, h, lp, bound


def block_eigenvalues(n, q, parity, k=4):
    W, h, up, dn, lp = block_matrix(n, q, parity)
    ev = sla.eigh(spectral.symmetrised(W), eigvals_only=True)
    return np.sort(np.asarray(ev, float))[::-1][:k]


def shoot(n, q, parity, lam):
    """ The exact eigenvector by two-sided three-term recurrence, normalised
    `sum_h Pi[h] v(h)^2 = 1`.  Returns `(v, h, log Pi, mismatch)`; `mismatch` is
    the relative disagreement of the two shots one step off the match point and
    is this route's own self-check. """
    h, up, dn, lp = block(n, q, parity)
    N = h.size
    d = lam - 1.0 + up + dn
    f = np.zeros(N)
    f[0] = 1.0
    f[1] = d[0]*f[0]/up[0]
    for i in range(1, N - 1):
        f[i + 1] = (d[i]*f[i] - dn[i]*f[i - 1])/up[i]
        if abs(f[i + 1]) > 1e250:
            break
    b = np.zeros(N)
    b[N - 1] = 1.0
    b[N - 2] = d[N - 1]*b[N - 1]/dn[N - 1]
    for i in range(N - 2, 0, -1):
        b[i - 1] = (d[i]*b[i] - up[i]*b[i + 1])/dn[i]
        if abs(b[i - 1]) > 1e250:
            break
    # match within sqrt(n) of the peak of pi -- both shots are stable there --
    # at the index where neither is near a node.
    win = np.flatnonzero(np.abs(h - n*ybar(q)) <= 2.0*np.sqrt(n))
    win = win[(win > 0) & (win < N - 1)]
    if win.size == 0:
        win = np.array([N//2])
    im = int(win[np.argmax(np.abs(f[win]*b[win]))])
    sc = f[im]/b[im]
    mismatch = float(abs(sc*b[im + 1]/f[im + 1] - 1.0))
    v = np.concatenate([f[:im + 1], sc*b[im + 1:]])
    lg = 2.0*np.log(np.abs(v) + 1e-320) + lp
    m = lg.max()
    lognorm = 0.5*(m + np.log(np.exp(lg - m).sum()))
    v = np.sign(v)*np.exp(np.log(np.abs(v) + 1e-320) - lognorm)
    if v[-1] < 0:
        v = -v
    return v, h, lp, mismatch


def exact_mode(n, q, parity=0, j=1):
    """ `(lambda_j, v, h, log Pi, mismatch)`: eigenvalue from the certified
    symmetrised solve, eigenvector from the recurrence. """
    ev = block_eigenvalues(n, q, parity, k=j + 1)
    lam = float(ev[j])
    v, h, lp, mm = shoot(n, q, parity, lam)
    return lam, v, h, lp, mm


# ------------------------------------------------------------- the stages
def stage_chain_gate(verbose=True):
    """ Tooth 0: the analytic weight chain used everywhere below IS the
    production lumped chain.  Nothing here may be quoted before this passes. """
    out = []
    for n in (6, 9, 12, 24):
        for q in (2, 3, 5):
            W = chains.orbit_transition(n, 0, q, 'same')
            d = 0.0
            for par in (0, 1):
                if par > n:
                    continue
                idx = np.arange(par, n + 1, 2)
                Wb, h, up, dn, lp = block_matrix(n, q, par)
                d = max(d, float(np.abs(W[np.ix_(idx, idx)] - Wb).max()))
            # and the block measure against the production reference (parity 0)
            lpp = chains.log_reference_masses(n, 0, q, 'same')[::2]
            _, _, _, lp0 = block(n, q, 0)
            dm = float(np.abs(lpp - lp0).max())
            out.append(dict(n=n, q=q, kernel_max_abs=d, log_measure_max_abs=dm))
            if verbose:
                print(f'  n={n:>3} q={q}: kernel {d:.2e}, log measure {dm:.2e}')
            assert d < 1e-13 and dm < 1e-12, 'analytic chain != production chain'
    return out


def stage_route_gate(verbose=True):
    """ Tooth 1: the recurrence route against `eigh`, where `eigh` is
    trustworthy.  Both parities, four `q`.  Includes `v(0)` itself. """
    out = []
    for q in (2, 3, 4, 5):
        for n in (24, 48, 96):
            for par in (0, 1):
                lam, ve, h, lp, bnd = eigh_mode(n, q, par)
                vs, _, _, mm = shoot(n, q, par, lam)
                if np.dot(ve, vs) < 0:
                    ve = -ve
                ok = bnd < 1e-9                 # the refusal bound, not a mask
                rel = float(np.abs(vs[ok]/ve[ok] - 1.0).max())
                r0 = float(abs(vs[0]/ve[0] - 1.0))
                out.append(dict(n=n, q=q, parity=par, max_rel=rel,
                                rel_at_all_zeros=r0, mismatch=mm,
                                eigh_bound_all_zeros=float(bnd[0]),
                                eigh_bound_all_ones=float(bnd[-1]),
                                components_certified=int(ok.sum()),
                                components=int(ok.size)))
                if verbose:
                    print(f'  n={n:>3} q={q} parity={par}: max rel diff '
                          f'{rel:.2e} over {ok.sum()}/{ok.size} certified '
                          f'components, at the extremal label {r0:.2e} '
                          f'(eigh refusal bound there {bnd[0]:.1e}), '
                          f'self-mismatch {mm:.1e}')
                assert rel < 1e-6, 'the two eigenvector routes disagree'
    return out


def stage_tail_wall(ns, qs=(2, 3, 4, 5), verbose=True):
    """ WHERE THE `eigh` ROUTE STOPS BEING ALLOWED TO ANSWER, per call rather
    than per memory: its own refusal bound at the two extremal labels against
    `n`.  This is the wall that makes this step need a second route at all, and
    it is a DIFFERENT wall from the `n = 2470` dynamic-range one that
    `ensemble.routes()` records for `weight_chain_curve` -- that one is about
    representing `eps_r`, this one about reading an eigenvector entry `O(n)`
    nats below its own norm.  The recurrence route's self-mismatch is printed
    alongside and does not move. """
    out = []
    for q in qs:
        for n in ns:
            lam, ve, h, lp, bnd = eigh_mode(n, q, 0)
            vs, _, _, mm = shoot(n, q, 0, lam)
            if np.dot(ve, vs) < 0:
                ve = -ve
            d0 = float(abs(ve[0]/vs[0] - 1.0))
            out.append(dict(n=n, q=q, bound_all_zeros=float(bnd[0]),
                            bound_all_ones=float(bnd[-1]),
                            eigh_error_all_zeros=d0, shoot_mismatch=mm))
            if verbose:
                print(f'  q={q} n={n:>5}: eigh refusal bound '
                      f'{bnd[0]:.1e} at all-zeros, {bnd[-1]:.1e} at all-ones'
                      f'   | eigh vs recurrence at all-zeros {d0:.1e}'
                      f'   | recurrence self-mismatch {mm:.1e}')
    return out


def stage_eigenvalue(ns, qs=(2, 3, 4, 5), verbose=True):
    """ The eigenvalue is an OUTPUT here, not an input: `n(1-lambda_j)` against
    `j * 2(q^2-1)/(q^2+1)` with nothing fitted, `j = 1,2,3`. """
    out = []
    for q in qs:
        th = theta_1(q)
        for n in ns:
            ev = block_eigenvalues(n, q, 0, k=4)
            got = [float(n*(1.0 - ev[j])) for j in (1, 2, 3)]
            out.append(dict(n=n, q=q, theta_1=th,
                            n_gap=got, ratio=[g/(j*th) for j, g
                                              in zip((1, 2, 3), got)]))
            if verbose:
                print(f'  q={q} n={n:>5}: n(1-lam_j) = '
                      + ' '.join(f'{g:.5f}' for g in got)
                      + f'   vs j*{th:.5f} = '
                      + ' '.join(f'{j*th:.5f}' for j in (1, 2, 3)))
    return out


def stage_pointwise(ns, qs=(2, 3, 4, 5), verbose=True):
    """ POINTWISE, never `L^2` (`PATTERN.md` 0.3): the relative residual of the
    form against the exact eigenvector at the two extremal labels and over the
    whole profile, and whether it falls like `1/n`.

    The profile-wide number is quoted on `|y - ybar| >= 0.1` because a RELATIVE
    residual is meaningless at the node, where the form and the truth both
    vanish and their nodes differ by `O(1)` in `h`; the absolute residual over
    ALL components, in units of `max|u|`, is reported alongside and has no such
    exclusion. """
    out = []
    for q in qs:
        yb = ybar(q)
        for n in ns:
            lam, v, h, lp, mm = exact_mode(n, q, 0, 1)
            u = np.sqrt(n)*G(h/n, q)
            far = np.abs(h/n - yb) >= 0.1
            rel = float(np.abs(v[far]/u[far] - 1.0).max())
            absn = float(np.abs(v - u).max()/np.abs(u).max())
            r0 = float(abs(v[0]/u[0] - 1.0))
            r1 = float(abs(v[-1]/u[-1] - 1.0))
            out.append(dict(n=n, q=q, rel_far=rel, rel_all_zeros=r0,
                            rel_all_ones=r1, abs_over_scale=absn,
                            n_times_rel_far=rel*n, mismatch=mm))
            if verbose:
                print(f'  q={q} n={n:>5}: max rel |y-ybar|>=0.1 {rel:.3e} '
                      f'(n x {rel*n:6.2f}) | all-zeros {r0:.3e} '
                      f'(n x {r0*n:5.2f}) | all-ones {r1:.3e} '
                      f'(n x {r1*n:5.2f}) | max abs/scale {absn:.3e}')
    return out


def stage_equation(ns, qs=(2, 3, 4, 5), verbose=True):
    """ The eigenvalue equation COMPONENTWISE, for the form, against the exact
    `lambda_1` -- and the same for the untilted ablation.

    `PATTERN.md` 2.5b: tabulate `n x deviation`, not the deviation.  A deviation
    that falls like `1/n` (so `n x` is flat) passes; one that stalls points at a
    fast coordinate; one that grows condemns the profile.  There is no fast
    coordinate in this family, and the form's `n x` is flat. """
    out = []
    for q in qs:
        yb = ybar(q)
        for n in ns:
            h, up, dn, lp = block(n, q, 0)
            lam = float(block_eigenvalues(n, q, 0, k=2)[1])
            far = np.abs(h/n - yb) >= 0.1
            rec = dict(n=n, q=q, lambda_1=lam)
            for name, prof in (('form', G), ('ablation_untilted', krawtchouk)):
                u = np.sqrt(n)*prof(h/n, q)
                nxt = np.concatenate([u[1:], [np.nan]])
                prv = np.concatenate([[np.nan], u[:-1]])
                with np.errstate(divide='ignore', invalid='ignore'):
                    rho = (up*(np.where(np.isnan(nxt), u, nxt) - u)
                           + dn*(np.where(np.isnan(prv), u, prv) - u))/u
                dev = np.abs(rho/(lam - 1.0) - 1.0)
                rec[f'{name}_max_dev'] = float(dev[far].max())
                rec[f'{name}_n_times_dev'] = float(dev[far].max()*n)
                rec[f'{name}_dev_all_zeros'] = float(dev[0])
                rec[f'{name}_dev_all_ones'] = float(dev[-1])
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>5}: FORM max dev '
                      f'{rec["form_max_dev"]:.3e} (n x '
                      f'{rec["form_n_times_dev"]:6.2f}); '
                      f'UNTILTED {rec["ablation_untilted_max_dev"]:.3e} '
                      f'(n x {rec["ablation_untilted_n_times_dev"]:8.1f}, '
                      f'at all-zeros {rec["ablation_untilted_dev_all_zeros"]:.3f},'
                      f' at all-ones {rec["ablation_untilted_dev_all_ones"]:.3f})')
    return out


def stage_amplitude(ns, qs=(2, 3, 4, 5), verbose=True):
    """ 2.7 by EVALUATION of the form, not by a second guess: `A/n -> 1 - q^-2`
    at the all-zeros label, plus the leader margin, which this family's form
    says is `O(1/n)` and NOT decided at leading order. """
    out = []
    for q in qs:
        c2 = amplitude_constant(q)
        for n in ns:
            lam, v, h, lp, mm = exact_mode(n, q, 0, 1)
            A0 = float(v[0]**2)
            A1 = float(v[-1]**2)
            out.append(dict(n=n, q=q, A_over_n=A0/n, predicted=c2,
                            n_times_excess=n*(A0/n - c2),
                            end_ratio=abs(v[-1]/v[0]),
                            n_times_end_deficit=n*(1.0 - abs(v[-1]/v[0])),
                            A_all_ones_over_n=A1/n))
            if verbose:
                print(f'  q={q} n={n:>5}: A/n = {A0/n:.6f} vs 1-q^-2 = '
                      f'{c2:.6f}   n(A/n - c) = {n*(A0/n - c2):6.3f}   '
                      f'|v(n)/v(0)| = {abs(v[-1]/v[0]):.6f} '
                      f'(n x deficit {n*(1-abs(v[-1]/v[0])):.3f})')
    return out


def stage_ablation_l2(ns, qs=(2, 3), verbose=True):
    """ The `L^2`-versus-pointwise instance, in this family.  The untilted
    Krawtchouk mode is `L^2`-accurate to `O(1/n)` and WRONG BY THE FACTOR
    `((q+1)/q)^2` at the amplitude label -- `2.25x` at `q = 2`.  This is
    `PATTERN.md` 0.3's warning with a number attached. """
    out = []
    for q in qs:
        for n in ns:
            lam, v, h, lp, mm = exact_mode(n, q, 0, 1)
            k = np.sqrt(n)*krawtchouk(h/n, q)
            k = k/np.sqrt((np.exp(lp)*k*k).sum())
            ov = float(abs((np.exp(lp)*k*v).sum()))
            out.append(dict(n=n, q=q, l2_overlap=ov, one_minus_overlap=1 - ov,
                            amp_ratio=float(k[0]**2/v[0]**2),
                            predicted_amp_ratio=float((q/(q + 1.0))**2)))
            if verbose:
                print(f'  q={q} n={n:>5}: L2 overlap with the untilted mode '
                      f'{ov:.6f} (1-ov = {1-ov:.2e}), while its amplitude at '
                      f'all-zeros is {k[0]**2/v[0]**2:.4f} x the truth '
                      f'(form says {(q/(q+1.0))**2:.4f})')
    return out


def stage_modes(ns, qs=(2, 3), verbose=True):
    """ The subleading modes come free, as in `graphs/star`: `u_j` is the
    probabilists' Hermite polynomial in the SAME profile,
    `u_j -> He_j(sqrt(n) G)/sqrt(j!)`.  `G` is `PATTERN.md` 0.5's Koenigs
    linearizer for this chain. """
    def He(j, x):
        return {1: x, 2: x*x - 1.0, 3: x**3 - 3.0*x}[j]

    out = []
    for q in qs:
        yb = ybar(q)
        for n in ns:
            for j in (2, 3):
                lam, v, h, lp, mm = exact_mode(n, q, 0, j)
                pred = He(j, np.sqrt(n)*G(h/n, q))/np.sqrt(float(math.factorial(j)))
                if np.dot(pred, v) < 0:
                    v = -v
                far = np.abs(h/n - yb) >= 0.1
                rel = float(np.abs(v[far]/pred[far] - 1.0).max())
                out.append(dict(n=n, q=q, j=j, rel_far=rel,
                                n_times_rel=rel*n))
                if verbose:
                    print(f'  q={q} n={n:>5} j={j}: max rel |y-ybar|>=0.1 '
                          f'{rel:.3e} (n x {rel*n:.2f})')
    return out


def stage_exponent(ns, qs=(2, 3, 4, 5), verbose=True):
    """ The exponent, MEASURED rather than assumed.  The derivation says
    `F = const (A/B)^alpha` with `alpha = theta/(4ps)` and that smoothness at
    the node forces `alpha = 1` for the dominant mode.  Read it back off the
    exact eigenvector at two labels far from the node,

        alpha_eff = ln|v(y1)/v(y2)| / ln| (A(y1)/B(y1)) / (A(y2)/B(y2)) | ,

    with `y1 = 1` (all-ones) and `y2 = 1/2`.  This is the tooth that would catch
    an exponent which reads the same at `q = 2` and differs elsewhere -- the
    mistake `PATTERN.md` 2.5b records `graphs/star` having had to spend a second
    `q` on.  `n` must be divisible by `4` so that `h = n/2` is in the even
    block. """
    out = []
    for q in qs:
        s = (q - 1.0)/(q + 1.0)

        def AB(y):
            return ((1.0 + s)*y - s)/((1.0 - s)*y + s)

        for n in ns:
            if n % 4:
                continue
            lam, v, h, lp, mm = exact_mode(n, q, 0, 1)
            i2 = int(np.flatnonzero(h == n//2)[0])
            a = float(np.log(abs(v[-1]/v[i2]))/np.log(abs(AB(1.0)/AB(0.5))))
            out.append(dict(n=n, q=q, alpha_eff=a, star_exponent=1.0/(q*q)))
            if verbose:
                print(f'  q={q} n={n:>5}: alpha_eff = {a:.5f}  (the form says '
                      f'1; the star-shaped alternative {1/(q*q):.5f})')
    return out


def stage_curve_gate(ns, qs=(2, 3), verbose=True):
    """ The end-to-end gate, and the one that would catch a NORMALISATION slip
    (the `L^2`-on-the-block-versus-on-the-whole-measure factor of `2` that
    `graphs/star` calls a silent factor): the form's amplitude against the
    amplitude read off the EXACT DEPTH-PROPAGATED CURVE, which is a different
    route with no eigensolve in it.  Reported in relative terms and in layers,
    the currency `PATTERN.md` 2.3 asks for. """
    from families.graphs.complete import phase1
    out = []
    for q in qs:
        c2 = amplitude_constant(q)
        for n in ns:
            lam, v, h, lp, mm = exact_mode(n, q, 0, 1)
            T, er, _ = phase1.row_curve(n, 0, q, 'same', eps_stop=1e-9)
            win = np.flatnonzero((er < 1e-6) & (er > 1e-9))
            if win.size < 5:
                continue
            A_curve = float((er[win]/lam**T[win]).mean())
            spread = float(np.ptp(er[win]/lam**T[win])/A_curve)
            A_form = c2*n
            A_vec = float(v[0]**2)
            out.append(dict(
                n=n, q=q, A_curve=A_curve, plateau_spread=spread,
                A_from_eigenvector=A_vec, A_from_form=A_form,
                eigenvector_vs_curve=A_vec/A_curve - 1.0,
                form_vs_curve=A_form/A_curve - 1.0,
                form_residual_layers=float(np.log(A_form/A_curve)/np.log(lam))))
            if verbose:
                print(f'  q={q} n={n:>4}: A(curve) {A_curve:.5f} (plateau '
                      f'spread {spread:.1e}) | A(eigenvector) {A_vec:.5f}, '
                      f'ratio-1 {A_vec/A_curve - 1:+.2e} | A(form) '
                      f'{A_form:.5f}, ratio-1 {A_form/A_curve - 1:+.4f} '
                      f'= {np.log(A_form/A_curve)/np.log(lam):+.2f} layers')
    return out


def main():
    t0 = time.time()
    ns = [int(x) for x in (sys.argv[1:] or
                           ['32', '64', '128', '256', '512', '1024'])]
    print(f'PREDICT: per (n, q) one dense eigh on ~n/2 states (largest '
          f'{max(ns)//2}, ~{(max(ns)//2/1000)**3*0.12:.3f} s) plus two O(n) '
          f'recurrences.  Four q, ~{len(ns)} sizes, plus the two gates at '
          f'n <= 96.  Seconds.  Cap {cap.CAP_SECONDS:.0f} s.')
    with cap.capped():
        print('\ntooth 0 -- the analytic chain IS the production chain')
        gate0 = stage_chain_gate()
        print('\ntooth 1 -- the recurrence route vs eigh, where eigh is sound')
        gate1 = stage_route_gate()
        print('\nwhere the eigh route must refuse (and the recurrence need not)')
        wall = stage_tail_wall(sorted(set(ns + [192, 384]))) 
        print('\nthe eigenvalue, quantised out of the form (j = 1,2,3)')
        eig = stage_eigenvalue(ns)
        print('\npointwise residual of the form (NEVER an L2 distance)')
        pw = stage_pointwise(ns)
        print('\nthe eigenvalue equation componentwise, and the ablation')
        eq = stage_equation(ns)
        print('\nthe amplitude, by evaluating the form')
        amp = stage_amplitude(ns)
        print('\nablation: L2-accurate and pointwise wrong')
        abl = stage_ablation_l2([n for n in ns if n <= 512])
        print('\nthe subleading modes, free')
        modes = stage_modes([n for n in ns if n <= 512])
        print('\nthe exponent, measured off the exact eigenvector')
        expo = stage_exponent(ns)
        print('\nend-to-end: the form vs the exact depth curve, in layers')
        curve = stage_curve_gate([n for n in ns if n <= 256])
    rec = dict(family='graphs/complete', sector='same',
               notion='anticoncentration/relative_weak',
               route='weight_chain_shooting',
               generated_by='families/graphs/complete/eigenvector.py',
               code_version=1, status='[D,V]',
               tolerance='pointwise relative, quoted per row',
               cost_seconds=round(time.time() - t0, 2),
               chain_gate=gate0, route_gate=gate1, tail_wall=wall,
               eigenvalue=eig,
               pointwise=pw, equation=eq, amplitude=amp,
               ablation_l2=abl, modes=modes, exponent=expo,
               curve_gate=curve)
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, 'reference', 'eigenvector.json')
    with open(path, 'w') as f:
        json.dump(rec, f, indent=1)
    print(f'\nwrote {path}  ({rec["cost_seconds"]} s)')


if __name__ == '__main__':
    main()
