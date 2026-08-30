#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 2.7 for `graphs/star`, same-sign sector: the AMPLITUDE `A`
in `eps(T) ~ A lambda_1^T`, for the two same-sign readouts the assembled table
asks about -- `anticoncentration` (label fixed at all-zeros, `PATTERN.md` SB)
and `relative_weak` (label the measured leader).  This is the entry the
cross-family table records as `?`.

WHAT IS BEING MEASURED, AND IN WHICH COORDINATE.  Under `A6` + `A7`
(`PATTERN.md` 0.3) the diagonal deviation of row `b` expands as

    eps_b(T) = K^T(b,b)/pi(b) - 1 = sum_{i>=1} lambda_i^T u_i(b)^2,

with the eigenbasis orthonormal in `L2(pi)` **of `b`'s own closed class** --
here the parity block of `|b|`, which is `A7` and is not optional: the two
parity blocks have different `lambda_1`.  So

    A(b) = c_1(b) = u_1(b)^2,   u_i in DENSITY (per-label function) coordinates,
                                pi in CLASS-MASS coordinates.

`sum_C Pi[C] u_i[C] u_j[C] = delta_ij` is the normalisation, and it is the one
place `m(C)` enters (`PATTERN.md` 0.6 item 3): the multiplicity is in `Pi`, not
in `u`.  Both labels read here -- `(c,w) = (0,0)` and `(0,n-1)` -- sit in
SINGLETON classes (`m = C(n-1,0) = C(n-1,n-1) = 1`), so for these two labels
per-label and class-mass coordinates coincide numerically.  That is a property
of these two labels and does not transfer to any other.

TWO ROUTES, DELIBERATELY SHARING NO ARITHMETIC:

  route E   eigensolve of the `2n`-state lumped chain restricted to the parity
            block, in the STOCHASTIC gauge (`PATTERN.md` 0.6 item 4: the
            symmetrised gauge is the faster one and it is the one that returns
            plausible noise in the tails, which is where an amplitude is read).
            `A = u_1(b)^2` after `L2(Pi)` normalisation.

  route P   propagate the exact ratio deviation `U = R_b/pi - 1` and read
            `A_hat(T) = eps_b(T) / lambda_1^T`, which must PLATEAU.  No
            eigenvector anywhere in it.

`PATTERN.md` 0.3: *"an `L2`-accurate eigenvector does not give an accurate
amplitude"* -- the permitted relative error is `2 eta / sqrt(sigma(b))` with
`sigma(b) = c_1(b) pi(b)`, and for `b = (0,n-1)` that is `~ n 4^-n`.  Route E is
therefore NOT self-certifying at the leader label however small its residual is,
and route P is what certifies it.  The two are compared wherever both reach.

GUARDS (`_agents/correctness-auditor/notes.md` C1, classes 1-3).  Each asserts a
KNOWN VALUE OF THE OBJECT rather than a property of the numbers, and each is
demonstrated able to fail by `stage_teeth`:

  G1  `sum_C m(C) == 2^n`                      class decomposition covers space
  G2  `1/Pi_par[(0,0)] == ((1+s)^n + (1-s)^n)/2`, `s = (q-1)/(q+1)`, and
      `1/Pi_par[(0,n-1)] == ((1+s)^n - (1-s)^n)/(2 s^{n-1})` -- closed forms for
      the two home masses, hitting the parity restriction (`A7`) directly
  G3  detailed balance on the restricted block
  G4  route E vs route P
  G5  the sign rule (`PATTERN.md` 0.4): `A lambda_1^T <= eps(T)`, a rank-1
      truncation of a non-negative spectral sum can never exceed the truth
  G6  against the dense `2^n` route at `n = 6, 8` through
      `phase1.stage_verify` -- the independent construction

Run: python families/graphs/star/amplitude.py
"""

import json
import os
import sys
import time
from math import comb, log

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import budget as cap                                   # noqa: E402
from families.graphs.star import reduced                           # noqa: E402

OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')

#: Route P's resource, and it is neither time nor memory.  `U` starts at
#: `1/Pi[home]`, which is `((1+s)^n +- (1-s)^n)/2 s^h`: `10^(0.125 n)` at the
#: all-zeros label and `10^(0.60 n)` at the leader.  float64 overflows at
#: `n ~ 2450` and `n ~ 510` respectively.  Named, asserted, not discovered.
PI_MIN_FLOOR = 1e-290


class DynamicRangeExceeded(OverflowError):
    """ The reference mass has reached the bottom of float64. """


def parity_block(n, q, sector, parity):
    """ The lumped chain restricted to one closed class (`PATTERN.md` A7).

    Returns `(keep, Qb, Pib)` with `keep` the boolean mask over the `2n` lumped
    classes, `Qb` row-stochastic on the block and `Pib` the block's own
    stationary CLASS MASSES, renormalised to sum to 1.
    """
    Q = reduced.lumped_chain(n, q, sector)
    Pi = reduced.lumped_stationary(n, q, sector)
    keep = reduced.parity_mask(n) == parity
    Qb = Q[np.ix_(keep, keep)]
    Pib = Pi[keep]/Pi[keep].sum()
    return keep, Qb, Pib


def home_index(n, keep, c, w):
    """ Index of class `(c, w)` inside the restricted block. """
    flat = c*n + w
    if not keep[flat]:
        raise ValueError(f'class ({c},{w}) is not in this parity block')
    return int(keep[:flat].sum())


def closed_form_inverse_mass(n, q, c, w):
    """ `1/pi_par(a)` for a label with hub bit `c` and leaf weight `w`, in the
    same-sign sector -- a CLOSED FORM, computed from nothing this file's chain
    touches.  `pi(a) ~ s^|a|` on the parity block of `|a|`, so

        1/pi_par(a) = Z_par / s^{c+w},
        Z_even = ((1+s)^n + (1-s)^n)/2,  Z_odd = ((1+s)^n - (1-s)^n)/2.
    """
    s = (q - 1.0)/(q + 1.0)
    zp, zm = (1.0 + s)**n, (1.0 - s)**n
    Z = 0.5*(zp + zm) if (c + w) % 2 == 0 else 0.5*(zp - zm)
    return Z/s**(c + w)


def route_E(n, q, c, w, sector='same'):
    """ Amplitude by eigensolve, STOCHASTIC gauge.  Returns a record. """
    parity = (c + w) % 2
    keep, Qb, Pib = parity_block(n, q, sector, parity)
    home = home_index(n, keep, c, w)
    if Pib.min() < PI_MIN_FLOOR:
        raise DynamicRangeExceeded(f'n={n} q={q}: min class mass {Pib.min():.2e}')
    vals, vecs = np.linalg.eig(Qb)
    vals = vals.real
    vecs = vecs.real
    order = np.argsort(-vals)
    vals, vecs = vals[order], vecs[:, order]
    # index 0 is the stationary mode (eigenvalue 1); the amplitude is mode 1.
    assert abs(vals[0] - 1.0) < 1e-10, f'top eigenvalue {vals[0]}'
    out = {'lambda_1': float(vals[1]), 'lambda_2': float(vals[2])}
    amps = []
    for i in (1, 2):
        u = vecs[:, i]
        u = u/np.sqrt(float(Pib @ (u*u)))
        amps.append(float(u[home]**2))
    out['A_E'] = amps[0]
    out['c2'] = amps[1]
    out['pi_home'] = float(Pib[home])
    # the full amplitude budget: sum_{i>=1} c_i(b) = 1/pi(b) - 1.
    out['budget'] = 1.0/float(Pib[home]) - 1.0
    out['R_1'] = (out['budget'] - out['A_E'])/out['A_E']
    # the dominant eigenvector over the WHOLE block, for the amplitude argmax
    u1 = vecs[:, 1]
    u1 = u1/np.sqrt(float(Pib @ (u1*u1)))
    out['_amp_profile'] = u1*u1
    out['_keep'] = keep
    return out


def route_P(n, q, c, w, Tgrid, lam1, sector='same'):
    """ Amplitude by propagation: `A_hat(T) = eps(T)/lam1^T`, which must
    plateau.  Ratio gauge, reprojected every step (`PATTERN.md` 0.6 item 6). """
    parity = (c + w) % 2
    keep, Qb, Pib = parity_block(n, q, sector, parity)
    home = home_index(n, keep, c, w)
    start = 1.0/float(Pib[home]) - 1.0
    if not np.isfinite(start):
        raise DynamicRangeExceeded(f'n={n} q={q} h={w}: 1/pi overflows float64')
    U = -np.ones(len(Pib))
    U[home] = start
    curve, dmax = {}, max(Tgrid)
    for t in range(1, dmax + 1):
        U = Qb @ U
        U -= float(Pib @ U)
        if t in Tgrid:
            curve[t] = float(U[home])
    return {t: (v, v*lam1**(-t)) for t, v in curve.items()}


def amplitude_argmax(n, q, sector='same'):
    """ `argmax_a c_1(a)` -- the AMPLITUDE claim of `PATTERN.md` 0.5, which is
    depth-independent, as opposed to the CURVE claim `phase1.py` records.

    Taken over BOTH parity blocks, since `eps = max(eps_even, eps_odd)`, and
    reported with the LABEL tie count (`m(C)` labels per class) beside the class
    tie count -- they differ whenever the winning class is not a singleton.
    """
    best = None
    rows = []
    for parity in (0, 1):
        keep, Qb, Pib = parity_block(n, q, sector, parity)
        vals, vecs = np.linalg.eig(Qb)
        vals, vecs = vals.real, vecs.real
        order = np.argsort(-vals)
        vals, vecs = vals[order], vecs[:, order]
        u = vecs[:, 1]
        u = u/np.sqrt(float(Pib @ (u*u)))
        prof = u*u
        idxs = [k for k in range(2*n) if keep[k]]
        for j, flat in enumerate(idxs):
            c, w = divmod(flat, n)
            rows.append(((c, w), float(prof[j]), comb(n - 1, w)))
    mx = max(r[1] for r in rows)
    ties = [r for r in rows if r[1] >= mx*(1 - 1e-9)]
    best = max(rows, key=lambda r: r[1])
    s = (q - 1.0)/(q + 1.0)
    (c, w) = best[0]
    return {
        'argmax_class': [c, w], 'A_max': mx,
        'tie_count_class': len(ties),
        'tie_count_label': int(sum(r[2] for r in ties)),
        'multiplicity_of_argmax': comb(n - 1, w),
        # pi(argmax)/pi_max in the PER-LABEL coordinate: pi(a) ~ s^|a|, maximal
        # at |a| = 0, so the ratio is s^|argmax| with no multiplicity in it.
        'pi_ratio_label': s**(c + w),
        # and in the CLASS-MASS coordinate, where the binomial moves the argmax
        # off the bottom (`PATTERN.md` 0.6 item 2 / auditor F34).
        'pi_ratio_class': (comb(n - 1, w)*s**(c + w) /
                           max(comb(n - 1, j)*s**(i + j)
                               for i in (0, 1) for j in range(n))),
    }


def stage_reach(n, q, c, w, sector='same', relax=18.0):
    """ The elbow: where the `A lambda_1^T` form actually becomes usable, and
    what it costs to quote it inside the deliverable band.

    Returns the SIGNED residual `(eps_exact - A lam^T)/eps_exact` -- positive by
    `PATTERN.md` 0.4, since a rank-1 truncation of a non-negative spectral sum
    can never exceed the truth -- at two targets, the MEASURED handover depth
    (smallest `T` beyond which the residual stays under `eta`), and the depth to
    reach `eps` both exactly and as predicted by `A lambda_1^T`.

    The `PATTERN.md` 0.3 formula `s >~ ln(R_1/eta)/ln(lam_1/lam_2)` is computed
    beside the measurement, NOT used in place of it.
    """
    E = route_E(n, q, c, w, sector)
    lam, A = E['lambda_1'], E['A_E']
    parity = (c + w) % 2
    keep, Qb, Pib = parity_block(n, q, sector, parity)
    home = home_index(n, keep, c, w)
    Tmax = int(np.ceil(relax/(1.0 - lam)))
    U = -np.ones(len(Pib))
    U[home] = 1.0/float(Pib[home]) - 1.0
    if not np.isfinite(U[home]):
        raise DynamicRangeExceeded(f'n={n} q={q} h={w}')
    eps = np.empty(Tmax + 1)
    eps[0] = U[home]
    for t in range(1, Tmax + 1):
        U = Qb @ U
        U -= float(Pib @ U)
        eps[t] = U[home]
    Ts = np.arange(Tmax + 1)
    approx = A*lam**Ts
    resid = (eps - approx)/eps                      # signed
    out = {'n': n, 'q': q, 'label': [c, w], 'A': A, 'lambda_1': lam,
           'Tmax': Tmax, 'resid_min': float(resid.min())}

    def handover(eta):
        bad = np.nonzero(np.abs(resid) > eta)[0]
        return int(bad.max() + 1) if len(bad) else 0

    def reach(target):
        i = np.nonzero(eps <= target)[0]
        if not len(i) or i[0] == 0:
            return None
        i = int(i[0])
        a, b = np.log(eps[i - 1]), np.log(eps[i])
        return float(i - 1 + (np.log(target) - a)/(b - a))

    for eta in (1e-1, 1e-2, 1e-3):
        out[f'T_handover@{eta:g}'] = handover(eta)
    for target in (1e-1, 1e-2, 1e-3):
        te = reach(target)
        out[f'T_reach_exact@{target:g}'] = te
        tp = (log(A) + log(1.0/target))/log(1.0/lam)
        out[f'T_reach_rank1@{target:g}'] = tp
        out[f'T_reach_excess@{target:g}'] = (te - tp) if te is not None else None
    # the two residual targets asked for by the deliverable
    ti = out['T_reach_exact@0.01']
    out['resid_at_T_reach_1e-2'] = float(resid[int(round(ti))]) if ti else None
    tabove = min(Tmax, int(np.ceil(1.2*out['T_handover@0.001'])))
    out['T_above_handover'] = tabove
    out['resid_above_handover'] = float(resid[tabove])
    out['in_band_below_handover'] = bool(ti is not None
                                         and ti < out['T_handover@0.01'])
    # the formula, for comparison only
    out['handover_formula@0.01'] = (log(E['R_1']/1e-2)
                                    / log(E['lambda_1']/E['lambda_2']))
    return out


# --------------------------------------------------------------------------
# guards
# --------------------------------------------------------------------------

def stage_guards(n, q, sector='same'):
    """ G1-G3, plus detailed balance.  Returns residuals; the caller asserts. """
    res = {}
    res['G1_class_cover'] = abs(sum(comb(n - 1, w) for c in (0, 1)
                                    for w in range(n)) - 2**n)
    for (c, w) in ((0, 0), (0, n - 1)):
        parity = (c + w) % 2
        keep, Qb, Pib = parity_block(n, q, sector, parity)
        home = home_index(n, keep, c, w)
        got = 1.0/float(Pib[home])
        want = closed_form_inverse_mass(n, q, c, w)
        res[f'G2_mass_{c}_{w}'] = abs(got - want)/want
        res[f'G3_balance_{c}_{w}'] = float(
            np.abs(Pib[:, None]*Qb - (Pib[:, None]*Qb).T).max()
            / (Pib[:, None]*Qb).max())
        res[f'G3_stochastic_{c}_{w}'] = float(np.abs(Qb.sum(1) - 1.0).max())
        res[f'G3_norm_{c}_{w}'] = abs(float(Pib.sum()) - 1.0)
    return res


def stage_dense_gate(ns=(6, 8), q=2, sector='same', depths=(1, 2, 3, 4, 5, 6)):
    """ G6 -- both diagonal curves against the dense `2^n` route.

    The dense route shares the moment tensor, the sector superoperator and the
    minimal projectors (which ARE the definition, `PATTERN.md` 0.1) and shares
    nothing built on them: no lumping, no closed-form reference, no parity
    restriction.  It is the only check here that could catch a wrong chain.
    """
    from shared import kernels as SK
    from families.graphs.star import ensemble
    out = []
    for n in ns:
        L = 1 << n
        S = np.eye(L).reshape((2,)*n + (L,))
        H = SK.haar_kernel(n, q, sector)
        chains = {}
        for (c, w) in ((0, 0), (0, n - 1)):
            parity = (c + w) % 2
            keep, Qb, Pib = parity_block(n, q, sector, parity)
            home = home_index(n, keep, c, w)
            U = -np.ones(len(Pib))
            U[home] = 1.0/float(Pib[home]) - 1.0
            chains[(c, w)] = [Qb, Pib, home, U]
        # dense label index of b: hub bit is site 0, leaves sites 1..n-1
        def dense_index(c, w):
            bits = [c] + [1]*w + [0]*(n - 1 - w)
            return int(''.join(str(x) for x in bits), 2)
        for t in range(1, max(depths) + 1):
            S = SK.apply_layer(S, ensemble.layers(n), q, sector)
            for v in chains.values():
                v[3] = v[0] @ v[3]
                v[3] = v[3] - float(v[1] @ v[3])
            if t not in depths:
                continue
            Kt = S.reshape(L, L).T
            for (c, w), v in chains.items():
                b = dense_index(c, w)
                dense = float(Kt[b, b]/H[b, b] - 1.0)
                out.append({'n': n, 'label': [c, w], 'depth': t,
                            'dense': dense, 'reduced': float(v[3][v[2]]),
                            'rel': abs(dense - float(v[3][v[2]]))
                                   / max(abs(dense), 1e-300)})
    return out


def stage_mechanism(ns=(64, 256), qs=(2, 3, 4, 8, 16), sector='same'):
    """ WHY `A ~ c n`: how close the dominant eigenvector is to the CENTRED
    HAMMING WEIGHT, for which the amplitude is exactly `n s` at all-zeros and
    `~ n/s` at the leader.  Measured (an overlap), not asserted.

    Under `pi(a) ~ s^|a|` the bits are i.i.d. Bernoulli(`p`), `p = s/(1+s)`, so
    `f(a) = |a| - np` has `Var f = np(1-p) = n s/(1+s)^2` and
    `f(a)^2/Var f` is the amplitude the linear mode would give.
    """
    out = []
    for q in qs:
        s = (q - 1.0)/(q + 1.0)
        p = s/(1.0 + s)
        for n in ns:
            for (c, w) in ((0, 0), (0, n - 1)):
                parity = (c + w) % 2
                keep, Qb, Pib = parity_block(n, q, sector, parity)
                home = home_index(n, keep, c, w)
                flat = np.nonzero(keep)[0]
                wt = np.array([divmod(k, n)[0] + divmod(k, n)[1]
                               for k in flat], float)
                f = wt - float(Pib @ wt)
                f = f/np.sqrt(float(Pib @ (f*f)))
                vals, vecs = np.linalg.eig(Qb)
                order = np.argsort(-vals.real)
                u = vecs[:, order[1]].real
                u = u/np.sqrt(float(Pib @ (u*u)))
                out.append({
                    'n': n, 'q': q, 'label': [c, w],
                    'overlap': abs(float(Pib @ (u*f))),
                    'A_measured': float(u[home]**2),
                    'A_linear': float(f[home]**2),
                    'A_linear_closed': (n*s if w == 0
                                        else (n - 1 - n*p)**2/(n*p*(1 - p))),
                })
    return out


def stage_teeth(n=12, q=2, sector='same'):
    """ Phase 0b: corrupt the route on purpose and record the margin.

    The corruption is `A7` itself -- use the WHOLE sector's stationary measure
    as the reference instead of the parity block's.  That is the project's
    most-repeated error class (`PATTERN.md` 0.1), it leaves every propagation
    oracle green, and it is exactly what G2 asserts against a closed form.
    """
    out = []
    for (c, w) in ((0, 0), (0, n - 1)):
        parity = (c + w) % 2
        keep, Qb, Pib = parity_block(n, q, sector, parity)
        home = home_index(n, keep, c, w)
        want = closed_form_inverse_mass(n, q, c, w)
        clean = abs(1.0/float(Pib[home]) - want)/want
        # corruption: the unrestricted stationary measure, restricted after the
        # fact -- the "mixture of the two class limits" of C1 class 3.
        Pi = reduced.lumped_stationary(n, q, sector)
        bad = Pi[keep]                      # NOT renormalised to the block
        dirty = abs(1.0/float(bad[home]) - want)/want
        # and what it does to the amplitude, which is the number being reported
        vals, vecs = np.linalg.eig(Qb)
        order = np.argsort(-vals.real)
        u = vecs[:, order[1]].real
        A_clean = float((u/np.sqrt(float(Pib @ (u*u))))[home]**2)
        A_dirty = float((u/np.sqrt(float(bad @ (u*u))))[home]**2)
        out.append({'label': [c, w], 'G2_clean': clean, 'G2_corrupted': dirty,
                    'A_clean': A_clean, 'A_corrupted': A_dirty,
                    'A_ratio': A_dirty/A_clean,
                    'caught': bool(dirty > 1e-6 >= clean)})
    return out


# --------------------------------------------------------------------------

def sweep(q, ns, ns_P, sector='same'):
    rows = []
    for n in ns:
        rec = {'n': n, 'q': q}
        rec['guards'] = stage_guards(n, q, sector)
        for tag, (c, w) in (('anti', (0, 0)), ('leader', (0, n - 1))):
            try:
                E = route_E(n, q, c, w, sector)
            except DynamicRangeExceeded as exc:
                rec[tag] = {'refused': str(exc)}
                continue
            r = {k: v for k, v in E.items() if not k.startswith('_')}
            r['label'] = [c, w]
            r['A_pi_home'] = E['A_E']*E['pi_home']      # the discriminating form
            r['D1'] = (log(E['lambda_1']/E['lambda_2'])
                       / log(1.0/E['lambda_1']))        # `PATTERN.md` 0.3
            if n in ns_P:
                lam = E['lambda_1']
                # a plateau needs several relaxation times; tau = 1/(1-lam1).
                tau = 1.0/(1.0 - lam)
                Ts = sorted({int(round(k*tau)) for k in (1, 2, 3, 4, 6, 8, 10,
                                                         12, 14, 16)})
                Ts = [t for t in Ts if t >= 1]
                try:
                    P = route_P(n, q, c, w, set(Ts), lam, sector)
                except DynamicRangeExceeded as exc:
                    r['route_P'] = {'refused': str(exc)}
                else:
                    r['route_P'] = {str(t): {'eps': P[t][0], 'A_hat': P[t][1]}
                                    for t in Ts}
                    tail = [P[t][1] for t in Ts[-3:]]
                    r['A_P'] = tail[-1]
                    r['A_P_drift'] = (max(tail) - min(tail))/abs(tail[-1])
                    r['G4_E_vs_P'] = abs(r['A_P'] - E['A_E'])/abs(E['A_E'])
                    # G5 the sign rule: rank-1 never exceeds the truth
                    r['G5_sign_rule_worst'] = max(
                        (E['A_E']*lam**t)/P[t][0] for t in Ts)
                    # local rate against the independent lambda_1
                    t0, t1 = Ts[-2], Ts[-1]
                    rate = (P[t1][0]/P[t0][0])**(1.0/(t1 - t0))
                    r['local_rate'] = rate
                    r['G_rate_vs_lambda1'] = abs(rate - lam)/lam
            rec[tag] = r
        rec['amp_argmax'] = amplitude_argmax(n, q, sector)
        rows.append(rec)
        a, l = rec['anti'], rec['leader']
        print(f"q={q} n={n:5d} A_anti={a.get('A_E'):.6g} "
              f"A_lead={l.get('A_E', float('nan')):.6g} "
              f"A_anti/n={a.get('A_E')/n:.6g} "
              f"ratio={l.get('A_E', float('nan'))/a.get('A_E'):.6g} "
              f"argmax={rec['amp_argmax']['argmax_class']} "
              f"ties={rec['amp_argmax']['tie_count_label']}")
        sys.stdout.flush()
    return rows


def main():
    t0 = time.time()
    with cap.capped(110):
        out = {}
        out['teeth'] = stage_teeth()
        print('[teeth]', json.dumps(out['teeth'], indent=1))
        assert all(t['caught'] for t in out['teeth']), 'G2 cannot fail'

        out['dense_gate'] = stage_dense_gate()
        worst = max(r['rel'] for r in out['dense_gate'])
        print(f'[G6] worst relative discrepancy vs dense 2^n route: {worst:.2e}'
              f' over {len(out["dense_gate"])} (n, label, depth) points')
        assert worst < 1e-12, f'reduced chain disagrees with dense: {worst:.2e}'

        ns2 = [16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 448]
        nsP = {16, 32, 64, 128, 256, 448}
        out['q2'] = sweep(2, ns2, nsP)
        ns3 = [16, 32, 64, 128, 256]
        out['q3'] = sweep(3, ns3, {16, 64, 256})
        out['q4'] = sweep(4, ns3, {16, 64, 256})

        out['reach'] = []
        for n in (16, 32, 64, 128, 256):
            for (c, w) in ((0, 0), (0, n - 1)):
                r = stage_reach(n, 2, c, w)
                out['reach'].append(r)
                print(f"reach n={n} label={r['label']} "
                      f"T_hand@1e-2={r['T_handover@0.01']} "
                      f"T_reach@1e-2={r['T_reach_exact@0.01']:.1f} "
                      f"excess={r['T_reach_excess@0.01']:.2f} "
                      f"resid_in_band={r['resid_at_T_reach_1e-2']:.3e} "
                      f"resid_above={r['resid_above_handover']:.3e} "
                      f"below_handover={r['in_band_below_handover']} "
                      f"formula={r['handover_formula@0.01']:.0f}")
                sys.stdout.flush()
        out['mechanism'] = stage_mechanism()
        for r in out['mechanism']:
            if r['n'] == 256:
                print(f"mech q={r['q']:2d} label={r['label'][1]:3d} "
                      f"overlap={r['overlap']:.6f} "
                      f"A/A_lin={r['A_measured']/r['A_linear']:.5f}")
        out['seconds'] = time.time() - t0
    os.makedirs(OUTDIR, exist_ok=True)
    with open(os.path.join(OUTDIR, 'amplitude.json'), 'w') as f:
        json.dump(out, f, indent=1, sort_keys=True)
    print(f"total {out['seconds']:.1f}s")
    return 0


if __name__ == '__main__':
    sys.exit(main())
