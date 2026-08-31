#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` 2.5b for `graphs/star`, same-sign sector: a POINTWISE closed form
for the dominant EIGENVECTOR itself, as an object, before and independently of
any amplitude.  The amplitude then falls out with no fitted constant, at every
label at once rather than at the two that happen to have been measured.

THE FORM.  Write `y = |a|/n` for the Hamming weight fraction of the label,
`s = (q-1)/(q+1)`, `ybar = (q-1)/(2q) = s/(1+s)` (the mean of `y` under `pi`),
`p = (q+1)^2/(2(q^2+1))`, `r = (q-1)^2/(2(q^2+1)) = p s^2` the two same-sign
gate weights, and `c_b` the hub bit.  Then, in DENSITY (per-label) coordinates
with the eigenbasis orthonormal in `L2(pi)` of `b`'s OWN PARITY BLOCK (`A7`),

    u_1(a)  =  sqrt(n) [ G(y) + c_b H(y)/(n-1) ]  (1 + O(1/n)),

    G(y)  =  (y - ybar)/sqrt(ybar(1-ybar))  *  [1 + 2q(y-ybar)/(q^2-1)]^(-1/q^2)
    H(y)  =  -2 S(y) G'(y)/(1/2 + S(y)),   S(y) = y p + (1-y) r.

`G` is the normalised degree-1 Krawtchouk mode TIMES A TILT.  The tilt is `1` at
`y = ybar` -- which is why the `L2(pi)` overlap with the plain linear mode tends
to `1` while the POINTWISE values at the two extremes are off by `23%` at `q=2`
(`working_notes.md`, 2026-08-30).  The tilt is the whole content of the form.

`H` is the hub bit's back-reaction.  The hub is a FAST coordinate -- every gate
touches it -- while the leaf weight is slow, so `H` is `O(1/n)` in the
eigenvector and `O(1)` in the eigenvalue EQUATION.  Dropping it costs nothing in
the amplitude and costs a factor of `~7` in the componentwise residual (stage B).

WHERE IT COMES FROM.  Not fitted: derived from the `2n`-state lumped chain by
adiabatic elimination of the hub bit, which turns `K u = lambda u` into a first
order ODE for `G` with `theta = n(1 - lambda_1) = 1 - q^-2` as the eigenvalue
input.  The derivation is in `theory_working_notes.tex`, the subsection deriving
the dominant eigenvector from the `2n`-state lumped chain ("Where it comes
from"); it introduces exactly one
approximation (`G` smooth on the scale `1/n`) and no free constant.

WHAT FALLS OUT, with no fitting anywhere:

    A(a)/n   ->  G(|a|/n)^2
    A(0,0)/n     ->  s ((q+1)/q)^(2/q^2)          = 1/sqrt6  at q=2
    A(0,n-1)/n   ->  (1/s) ((q-1)/q)^(2/q^2)      = 3/sqrt2  at q=2
    ratio        ->  s^(-2(1-q^-2))               = 3^(3/2)  at q=2
    A(0,n-1) - A(1,n-1)  ->  (4/q) ((q-1)/q)^(2/q^2)   >  0  -- the LEADER

The last line derives the leader label rather than measuring it: the amplitude
argmax is `(0,n-1)` and not the all-ones label `(1,n-1)`, by a margin that is a
constant in `n` and is set entirely by `H`.

THREE CONSTRAINTS, cheapest first, each able to fail (stages B, C, D):

  B  the eigenvalue equation AT EVERY COMPONENT against the closed-form
     `lambda_1`, i.e. the local rate `[(Qu)-u]/u` at every state
  C  the ratio `u_1(0,n-1)/u_1(0,0) -> -s^(-(1-q^-2))` (`-3^(3/4)` at `q=2`)
  D  the POINTWISE relative residual against exact data, at both labels and at
     every component -- never an `L2` distance, which `PATTERN.md` 2.5b and 0.3
     say is structurally unable to certify an amplitude

Run: python families/graphs/star/eigenvector.py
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

from shared import budget as cap                                   # noqa: E402
from shared import kernels as K                                    # noqa: E402
from families.graphs.star import reduced                           # noqa: E402

OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')

#: `PATTERN.md` 0.3: a relative rate is `0/0` at the node `y = ybar`, where the
#: eigenvector changes sign.  Components below this fraction of the peak are
#: excluded from RELATIVE residuals and reported as a count, never silently.
NODE_TOL = 0.15


# ------------------------------------------------------------------ the form
def constants(q):
    """ Every constant this file uses, from `q` alone.  No fitting. """
    s = (q - 1.0)/(q + 1.0)
    p, r = K.gate_weights(q)              # (q+1)^2/(2(q^2+1)), (q-1)^2/(2(q^2+1))
    return {'s': s, 'p': p, 'r': r,
            'ybar': (q - 1.0)/(2.0*q),    # = s/(1+s)
            'theta': 1.0 - q**-2.0,       # n(1-lambda_1); `theory.tex`'s
                                          # eigenvalue form n(1-lambda_j)=j(1-q^-2)
            'tilt_exp': 1.0/q**2,         # = 1 - theta
            'tilt_slope': 2.0*q/(q*q - 1.0)}


def G(y, q, tilt=True):
    """ The profile: normalised degree-1 Krawtchouk mode times the tilt. """
    C = constants(q)
    yb = C['ybar']
    lin = (y - yb)/np.sqrt(yb*(1.0 - yb))
    if not tilt:
        return lin
    return lin*(1.0 + C['tilt_slope']*(y - yb))**(-C['tilt_exp'])


def dG(y, q):
    """ `G'(y)`, in closed form. """
    C = constants(q)
    yb, e, b = C['ybar'], C['tilt_exp'], C['tilt_slope']
    a = 1.0/np.sqrt(yb*(1.0 - yb))
    t = 1.0 + b*(y - yb)
    return a*t**(-e) - a*(y - yb)*e*b*t**(-e - 1.0)


def profile(n, q, states, hub=True, tilt=True):
    """ `u_1` predicted at each `(c, w)` in `states`, DENSITY coordinates,
    `L2(pi)`-normalised by construction (no normalisation is applied here: the
    `sqrt(n)` prefactor IS the normalisation, and stage D checks it). """
    C = constants(q)
    k = np.array([c + w for c, w in states], float)
    cb = np.array([c for c, w in states], float)
    y = k/n
    F = np.sqrt(n)*G(y, q, tilt=tilt)
    if not hub:
        return F
    S = y*C['p'] + (1.0 - y)*C['r']
    H = -2.0*S*(np.sqrt(n)*dG(y, q))/(0.5 + S)
    return F + cb*H/(n - 1.0)


def amplitude_closed(q):
    """ The two amplitude constants and their ratio, from `G` alone. """
    C = constants(q)
    s, e = C['s'], C['tilt_exp']
    return {'c_anti': s*((q + 1.0)/q)**(2*e),
            'c_leader': (1.0/s)*((q - 1.0)/q)**(2*e),
            'ratio': s**(-2.0*C['theta']),
            'leader_margin': (4.0/q)*((q - 1.0)/q)**(2*e)}


# --------------------------------------------------------------- exact data
def block(n, q, parity, sector='same'):
    """ The parity-restricted lumped chain (`A7`): `(Qb, Pib, states)`. """
    Q = reduced.lumped_chain(n, q, sector)
    Pi = reduced.lumped_stationary(n, q, sector)
    keep = reduced.parity_mask(n) == parity
    allst = [(c, w) for c in (0, 1) for w in range(n)]
    st = [allst[i] for i in range(2*n) if keep[i]]
    return Q[np.ix_(keep, keep)], Pi[keep]/Pi[keep].sum(), st


def exact_u1(n, q, parity, sector='same', wrong_pi=False):
    """ Exact `lambda_1` and `u_1` in density coordinates, `L2(Pi)`-normalised
    on the parity block, signed positive at the largest `|a|`.

    `wrong_pi=True` is the `A7` tooth: normalise against the whole sector's
    stationary measure instead of the block's own.  It is the silent factor of
    exactly `2.0000` that every propagation oracle is blind to.
    """
    Qb, Pib, st = block(n, q, parity, sector)
    if wrong_pi:
        Pi = reduced.lumped_stationary(n, q, sector)
        keep = reduced.parity_mask(n) == parity
        Pib = Pi[keep]                       # NOT renormalised within the block
    vals, vecs = np.linalg.eig(Qb)
    vals, vecs = vals.real, vecs.real
    order = np.argsort(-vals)
    vals, vecs = vals[order], vecs[:, order]
    assert abs(vals[0] - 1.0) < 1e-10, f'top eigenvalue {vals[0]}'
    u = vecs[:, 1]
    u = u/np.sqrt(float(Pib @ (u*u)))
    k = np.array([c + w for c, w in st], float)
    if u[int(np.argmax(k))] < 0:
        u = -u
    return float(vals[1]), u, st, Pib


# -------------------------------------------------------------------- stages
def stage_gate(ns=(6, 8)):
    """ The independent construction: `reduced.assert_lumped` compares the `2n`
    chain this whole file rests on against the dense `2^n` route, which shares
    no lumping, no closed-form reference and no parity restriction. """
    out = []
    for n in ns:
        res = reduced.assert_lumped(n, 2, 'same')
        out.append({'n': n, 'residuals': {k: float(v)
                                          for k, v in res.items()}})
    return out


def stage_B_eigenequation(qs, ns):
    """ CONSTRAINT 1.  The local rate `[(Qu)-u]/u` at EVERY component, against
    the exact `lambda_1` -- and against the closed form `1 - (1-q^-2)/n`.

    Both the two-component form and the hub-free one are reported: the point is
    that the hub-free form FAILS this test by a factor of `~7` while remaining
    the correct amplitude form, because the hub's back-reaction enters the
    equation at the same order as the eigenvalue itself.
    """
    rows = []
    for q in qs:
        th = constants(q)['theta']
        for n in ns:
            for parity in (0, 1):
                Qb, _, st = block(n, q, parity)
                lam, _, _, _ = exact_u1(n, q, parity)
                rec = {'q': q, 'n': n, 'parity': parity,
                       'lambda_1': lam,
                       'lambda_closed': 1.0 - th/n,
                       'lambda_rel_err': abs(lam - (1.0 - th/n))/(1.0 - lam)}
                for tag, hub in (('two_component', True), ('hub_free', False)):
                    up = profile(n, q, st, hub=hub)
                    msk = np.abs(up) > NODE_TOL*np.abs(up).max()
                    rate = (Qb @ up - up)[msk]/up[msk]
                    rec[tag] = float(np.abs(rate/(lam - 1.0) - 1.0).max())
                    rec[tag + '_vs_closed'] = float(
                        np.abs(rate/(-th/n) - 1.0).max())
                rec['excluded_at_node'] = int(
                    (np.abs(profile(n, q, st)) <=
                     NODE_TOL*np.abs(profile(n, q, st)).max()).sum())
                rows.append(rec)
    return rows


def stage_C_ratio(qs, ns):
    """ CONSTRAINT 2.  `u_1(0,n-1)/u_1(0,0) -> -s^(-(1-q^-2))`, the square root
    of the independently measured amplitude ratio (`-3^(3/4)` at `q=2`).

    The two labels sit in DIFFERENT parity blocks (`|a| = n-1` and `0`), so this
    is also an `A7` statement: each is normalised in its own block.
    """
    rows = []
    for q in qs:
        C = constants(q)
        pred = -C['s']**(-C['theta'])
        for n in ns:
            v = {}
            for tag, (c, w) in (('anti', (0, 0)), ('leader', (0, None))):
                w = n - 1 if w is None else w
                _, u, st, _ = exact_u1(n, q, (c + w) % 2)
                v[tag] = float(u[st.index((c, w))])
            # sign convention: u is positive at large |a| in each block, so the
            # anticoncentration end is negative.  Restore the relative sign.
            meas = v['leader']/(-abs(v['anti']))
            rows.append({'q': q, 'n': n, 'u_anti': v['anti'],
                         'u_leader': v['leader'], 'ratio': meas,
                         'ratio_closed': pred,
                         'rel': abs(meas/pred - 1.0)})
    return rows


def stage_D_pointwise(qs, ns):
    """ CONSTRAINT 3.  POINTWISE relative residual `|u_exact/u_form - 1|`, at
    the two labels and as a max over every component away from the node.

    Never an `L2` distance: `PATTERN.md` 0.3 says an `L2`-accurate eigenvector
    pins the amplitude only to `2 eta/sqrt(sigma(b))`, and this family's own
    measurement (`working_notes.md`) is a `1.2e-3` `L2` error sitting beside a
    `23%` amplitude error, at `pi_max` rather than in the tail.
    """
    rows = []
    for q in qs:
        cc = amplitude_closed(q)
        for n in ns:
            rec = {'q': q, 'n': n}
            for parity in (0, 1):
                lam, u, st, _ = exact_u1(n, q, parity)
                up = profile(n, q, st)
                msk = np.abs(up) > NODE_TOL*np.abs(up).max()
                rec[f'max_rel_par{parity}'] = float(
                    np.abs(u[msk]/up[msk] - 1.0).max())
            for tag, (c, w) in (('anti', (0, 0)), ('leader', (0, None))):
                w = n - 1 if w is None else w
                _, u, st, _ = exact_u1(n, q, (c + w) % 2)
                i = st.index((c, w))
                up = profile(n, q, st)[i]
                rec[tag + '_u_exact'] = float(u[i])
                rec[tag + '_u_form'] = float(up)
                rec[tag + '_rel'] = float(abs(u[i]/up - 1.0))
                rec[tag + '_A_over_n'] = float(u[i]**2/n)
            rec['c_anti_closed'] = cc['c_anti']
            rec['c_leader_closed'] = cc['c_leader']
            rec['c_anti_rel'] = abs(rec['anti_A_over_n']/cc['c_anti'] - 1.0)
            rec['c_leader_rel'] = abs(
                rec['leader_A_over_n']/cc['c_leader'] - 1.0)
            rows.append(rec)
    return rows


def stage_leader(qs, ns):
    """ The leader label, DERIVED.  `A(0,n-1) - A(1,n-1) -> (4/q)((q-1)/q)^(2/q^2)`
    -- a positive constant in `n`, so the amplitude argmax is `(0,n-1)` and not
    the heavier all-ones label `(1,n-1)`.

    This is the sharpest available test of the hub term `H`: the two states are
    adjacent in `|a|` and their amplitudes differ only at `O(1/n)`, so the
    margin is a difference of two nearly equal measured numbers and the form has
    to get its `O(1/n)` term right to predict it at all.  The hub-free form gets
    the SIGN wrong.
    """
    rows = []
    for q in qs:
        pred = amplitude_closed(q)['leader_margin']
        for n in ns:
            A = {}
            for (c, w) in ((0, n - 1), (1, n - 1)):
                _, u, st, _ = exact_u1(n, q, (c + w) % 2)
                A[(c, w)] = float(u[st.index((c, w))]**2)
            marg = A[(0, n - 1)] - A[(1, n - 1)]
            # what the hub-free form would predict for the same margin
            hub_free = (n*G((n - 1.0)/n, q)**2 - n*G(1.0, q)**2)
            rows.append({'q': q, 'n': n, 'margin': marg,
                         'margin_closed': pred,
                         'rel': abs(marg/pred - 1.0),
                         'margin_hub_free_form': float(hub_free),
                         'sign_ok': bool(marg > 0)})
    return rows


def stage_parity(qs, ns):
    """ The even/odd `lambda_1` splitting, and the mechanism the form supplies.

    `pi` makes the `n` label bits i.i.d. Bernoulli(`ybar`).  A parity block is
    that product measure CONDITIONED on the parity of `|a|`, and conditioning a
    product measure on a parity changes it by `(1-2 ybar)^n = q^-n`.  So the two
    blocks are the same chain to `O(q^-n)` -- which is why one `G` serves both,
    and it predicts the splitting decays like `q^-n`.

    `theory_working_notes.tex` records the splitting as "geometric with ratio ~0.53 per unit
    `n`" at `q=2` and refutes upstream's `1/n^2`.  `q^-n` is the closed form for
    that `0.53`, and it is checked here at three `q` rather than one.
    """
    rows = []
    for q in qs:
        prev = None
        for n in ns:
            le, _, _, _ = exact_u1(n, q, 0)
            lo, _, _, _ = exact_u1(n, q, 1)
            d = le - lo
            rows.append({'q': q, 'n': n, 'split': d,
                         'ratio_to_n_minus_2': (d/prev) if prev else None,
                         'q_pow_minus_2': q**-2.0})
            prev = d
    return rows


def stage_ladder(qs, ns, jmax=3):
    """ The rest of the top of the spectrum, which the same derivation supplies
    for free and which nothing here fits.

    Smoothness of `G` at the node `y = ybar` QUANTISES the ODE: the exponent
    there is `theta N(ybar)/D'(ybar)` and must be a positive integer `j`, so

        n(1 - lambda_j)  ->  j (1 - q^-2),        j = 1, 2, 3, ...
        u_j              ->  He_j(x)/sqrt(j!),    x = sqrt(n) G(y),

    with `He_j` the probabilists' Hermite polynomial.  `G` is the Koenigs /
    Schroeder linearizer of `PATTERN.md` 0.5: every mode at the top is a
    polynomial in the SAME coordinate, and `j=1` is the amplitude-carrying one.

    This DERIVES two things `theory_working_notes.tex` had as `[F]`: the gap constant
    `1-q^-2`, and the equally spaced ladder `1-lambda_2 = 2(1-lambda_1)`.
    """
    rows = []
    for q in qs:
        th = constants(q)['theta']
        for n in ns:
            Qb, Pib, st = block(n, q, 0)
            vals, vecs = np.linalg.eig(Qb)
            vals, vecs = vals.real, vecs.real
            o = np.argsort(-vals)
            vals, vecs = vals[o], vecs[:, o]
            k = np.array([c + w for c, w in st], float)
            x = np.sqrt(n)*G(k/n, q)
            He = [x, (x*x - 1.0)/np.sqrt(2.0),
                  (x**3 - 3.0*x)/np.sqrt(6.0)]
            rec = {'q': q, 'n': n}
            for j in range(1, jmax + 1):
                u = vecs[:, j]
                u = u/np.sqrt(float(Pib @ (u*u)))
                pred = He[j - 1]
                if float(np.dot(u, pred)) < 0:
                    u = -u
                msk = np.abs(pred) > NODE_TOL*np.abs(pred).max()
                rec[f'theta_{j}'] = n*(1.0 - vals[j])
                rec[f'theta_{j}_closed'] = j*th
                rec[f'theta_{j}_rel'] = abs(n*(1.0 - vals[j])/(j*th) - 1.0)
                rec[f'u_{j}_pointwise_rel'] = float(
                    np.abs(u[msk]/pred[msk] - 1.0).max())
            rows.append(rec)
    return rows


def stage_teeth(n=128, q=2):
    """ Plant defects the checks must catch.  Each is a KNOWN wrong value of the
    object, not a perturbation of the numbers.
    """
    out = []

    # (a) A7: normalise the eigenvector against the whole sector's stationary
    #     measure rather than the parity block's own.  The classic silent 2.0.
    _, u_ok, st, _ = exact_u1(n, q, 1)
    _, u_bad, _, _ = exact_u1(n, q, 1, wrong_pi=True)
    i = st.index((0, n - 1))
    up = profile(n, q, st)[i]
    out.append({'tooth': 'A7_wrong_stationary_measure',
                'A_ratio_bad_over_good': float(u_bad[i]**2/u_ok[i]**2),
                'pointwise_rel_good': float(abs(u_ok[i]/up - 1.0)),
                'pointwise_rel_bad': float(abs(u_bad[i]/up - 1.0)),
                'caught': bool(abs(u_bad[i]/up - 1.0) > 0.1)})

    # (b) drop the tilt -- i.e. use the plain degree-1 Krawtchouk mode, which is
    #     `L2`-accurate to 1.2e-3 and pointwise wrong by 23% at q=2.  The tooth
    #     is that the error does NOT decay with n.
    errs = {}
    for nn in (64, 128, 256):
        _, u, st2, _ = exact_u1(nn, q, 0)
        j = st2.index((0, 0))
        errs[nn] = float(abs(u[j]/(np.sqrt(nn)*G(0.0, q, tilt=False)) - 1.0))
    out.append({'tooth': 'tilt_dropped_pure_krawtchouk',
                'pointwise_rel': errs,
                'decays': bool(errs[256] < errs[64]/2.0),
                'caught': bool(errs[256] > 0.1)})

    # (c) the q=2 collision the brief warns about: at q=2 the tilt exponent
    #     1/q^2 = 1/4 and the alternative reading 1-q^-2 = 3/4 are different
    #     numbers, but 2/(q^2+1) and q/(q^2+1) both read 0.4 there.  Check the
    #     WRONG exponent is refuted at q=2 as well as at q=3.
    wrong = {}
    for qq in (2, 3, 4):
        C = constants(qq)
        s = C['s']
        bad = s*((qq + 1.0)/qq)**(2*C['theta'])       # exponent 2(1-q^-2)
        good = amplitude_closed(qq)['c_anti']
        wrong[qq] = {'good': good, 'wrong_exponent': bad,
                     'rel': abs(bad/good - 1.0)}
    out.append({'tooth': 'tilt_exponent_1_over_q2_vs_1_minus_q^-2',
                'by_q': wrong,
                'caught': bool(min(wrong[qq]['rel'] for qq in wrong) > 0.05)})
    return out


def main():
    t0 = time.time()
    with cap.capped(110):
        out = {}
        out['gate'] = stage_gate()
        worst = max(max(r['residuals'].values()) for r in out['gate'])
        print(f'[gate] lumped vs dense 2^n: worst {worst:.2e}')
        assert worst < 1e-12, f'the 2n chain disagrees with dense: {worst:.2e}'

        out['teeth'] = stage_teeth()
        print('[teeth]', json.dumps(out['teeth'], indent=1))
        assert all(t['caught'] for t in out['teeth']), 'a tooth did not bite'

        qs, ns = (2, 3, 4, 5), (32, 64, 128, 256)
        out['B_eigenequation'] = stage_B_eigenequation(qs, ns)
        for r in out['B_eigenequation']:
            if r['parity'] == 0:
                print(f"[B] q={r['q']} n={r['n']:4d}  two-component "
                      f"{r['two_component']:.3e} (n x = "
                      f"{r['n']*r['two_component']:5.2f})   hub-free "
                      f"{r['hub_free']:.3f}")

        nsD = (16, 32, 64, 128, 256, 448)
        out['C_ratio'] = stage_C_ratio((2, 3, 4), nsD)
        for r in out['C_ratio']:
            if r['n'] in (64, 448):
                print(f"[C] q={r['q']} n={r['n']:4d} ratio {r['ratio']:.6f} "
                      f"vs closed {r['ratio_closed']:.6f}  rel {r['rel']:.2e}")

        out['D_pointwise'] = stage_D_pointwise((2, 3, 4, 5), nsD)
        for r in out['D_pointwise']:
            print(f"[D] q={r['q']} n={r['n']:4d} anti {r['anti_rel']:.2e} "
                  f"leader {r['leader_rel']:.2e} allstates "
                  f"{max(r['max_rel_par0'], r['max_rel_par1']):.2e}  "
                  f"c_anti {r['anti_A_over_n']:.6f}/{r['c_anti_closed']:.6f} "
                  f"c_lead {r['leader_A_over_n']:.6f}/"
                  f"{r['c_leader_closed']:.6f}")

        out['leader'] = stage_leader((2, 3, 4), (32, 64, 128, 256, 448))
        for r in out['leader']:
            print(f"[leader] q={r['q']} n={r['n']:4d} margin {r['margin']:.6f} "
                  f"vs closed {r['margin_closed']:.6f} rel {r['rel']:.2e} "
                  f"hub-free form would say {r['margin_hub_free_form']:+.4f}")

        out['parity'] = stage_parity((2, 3, 4), range(8, 25, 2))
        for r in out['parity']:
            if r['n'] >= 18:
                print(f"[parity] q={r['q']} n={r['n']:3d} split {r['split']:.3e}"
                      f" ratio/2 steps {r['ratio_to_n_minus_2']:.5f} vs "
                      f"q^-2 {r['q_pow_minus_2']:.5f}")

        out['ladder'] = stage_ladder((2, 3, 4, 5), (128, 256, 448))
        for r in out['ladder']:
            print(f"[ladder] q={r['q']} n={r['n']:4d} "
                  f"n(1-lam_j) = {r['theta_1']:.5f} {r['theta_2']:.5f} "
                  f"{r['theta_3']:.5f}  vs j(1-q^-2) = "
                  f"{r['theta_1_closed']:.5f} {r['theta_2_closed']:.5f} "
                  f"{r['theta_3_closed']:.5f} | Hermite pointwise "
                  f"{r['u_1_pointwise_rel']:.2e} {r['u_2_pointwise_rel']:.2e} "
                  f"{r['u_3_pointwise_rel']:.2e}")

        out['closed_forms'] = {str(q): {**constants(q), **amplitude_closed(q)}
                               for q in (2, 3, 4, 5)}
        out['seconds'] = time.time() - t0
    os.makedirs(OUTDIR, exist_ok=True)
    with open(os.path.join(OUTDIR, 'eigenvector.json'), 'w') as f:
        json.dump(out, f, indent=1, sort_keys=True)
    print(f"total {out['seconds']:.1f}s")
    return 0


if __name__ == '__main__':
    sys.exit(main())
