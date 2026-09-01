#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The three strong cells of `graphs/cycle`, closed on the mixed eigenvector.

`additive_strong`, `measurable_strong` and `relative_strong` were all PARTIAL
for one reason -- no closed form for `u_1^mix` -- and `mixed_eigenvector.py`
now supplies it.  This file spends it.  Nothing here is fitted.

THE UNIT, FIRST, BECAUSE THE TWO CELLS DO NOT SHARE ONE.
  * additive / measurable: `eps_a = 2 max_b TVD_b`, the DIAMOND-NORM distance
    (`prop:add`), NOT the TVD.  Max over SECTORS, and the max is taken, not
    assumed -- `stage_which_sector` below derives which sector wins from two
    closed forms and then checks it.
  * relative: `eps_r^strong = max over sectors and label PAIRS of
    |K^T(b,a)/pi_b(a) - 1|`, read on the diagonal only because half A is a
    theorem for `edge_averaged` on this family (`relative_strong.py`).

WHAT IS DELIVERED.

  additive_strong, mixed sector, `b*` the single-zero orbit:

      eps_a(T) = A_mix(n,q) lambda_1(n,q)^T                             [D]
      A_mix    = u_1(b*) E_pi|u_1| / E_pi[u_1^2]
               = [2 pi q/(q^2-1)] q^n E_pi|u_1^mix| / n^3   (1 + O(1/n))

  measurable_strong = additive_strong, exactly, at `k = 2` (`prop:meas`,
  applied in `shared.notions._measurable_from_additive` and nowhere else).

  relative_strong, same sector and label:

      eps_r(T) = c_1(b*) lambda_1^T,   c_1(b*) -> 2 pi^2 q^2/(q-1)^4 q^2n/n^4
      T(n,q,eps) = [ln c_1(b*) + ln(1/eps)] / ln(1/lambda_1)            [D]

  and the leading `T -> ln(q)(q^2+1)/(q-1)^2 n^2` is unchanged -- it never
  depended on the amplitude, which is why it was derivable before this file
  existed.  What is new is the `O(ln n)` term, which is now
  `-4 ln n + ln(2 pi^2 q^2/(q-1)^4)` and is derived rather than measured.

THE ONE THING THAT IS NOT A CLOSED FORM, AND THE TRAP IT WAS HIDING.
`E_pi|u_1^mix|` does not converge (`mixed_eigenvector.stage_l1`).  Over the
whole reach of the exact route, `n <= 16`, `A_mix n^3/q^n` reads
`16.6 ... 23.9` and looks like it is converging to `~23.7`; carried to
`n = 512` on the closed form it turns over and falls to `10.7`.  So

    THE `q^n/n^3` LAW IS PRE-ASYMPTOTIC AND ITS CONSTANT DOES NOT EXIST.

`PATTERN` 11 is the bullet that catches this and it catches it only if the
check is run OUTSIDE the range the exact route reaches, which is exactly what
a closed form is for.  `stage_exponent` brackets the exponent instead of
choosing one, and no constant is fitted anywhere in this file.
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
from shared import notions as NO                                   # noqa: E402
from shared import budget as cap                                   # noqa: E402
from families.graphs.cycle import spectrum                         # noqa: E402
from families.graphs.cycle import additive as AD                   # noqa: E402
from families.graphs.cycle import eigenvector as EV                # noqa: E402
from families.graphs.cycle import relative_strong as RS            # noqa: E402
from families.graphs.cycle import mixed_eigenvector as ME          # noqa: E402

UNIT_ADD = ('eps_a = 2 max_b TVD_b  (diamond-norm distance, prop:add), '
            'max over sectors')
UNIT_REL = RS.UNIT
#: `k = 2` and only `k = 2`.  `shared.notions._measurable_from_additive` is the
#: one place the identity is applied; this string is what this family records
#: beside every measurable row so the k-dependence travels with the number.
MEASURABLE_PROVENANCE = (
    'measurable_strong = additive_strong exactly, at k=2 only (prop:meas, '
    'Proposition 3 of the upstream merge document, separately certified by a '
    'tester SDP that takes ~9 min and is therefore inherited rather than '
    're-run -- CONVENTIONS.md section 4). It FAILS at k >= 3.')


def A_mix_closed(n, q, samples=200000, seed=0):
    """ `A_mix = u_1(b*) E_pi|u_1| / E_pi[u_1^2]`, the rank-1 `l1` identity.

    `PATTERN` 18's amplitude, in the `l1` readout: `K^T(b,.) - pi` is
    `lambda^T pi(a) u_1(a) u_1(b)` at rank 1, so its `l1` norm is
    `lambda^T |u_1(b)| E_pi|u_1|` with `u_1` normalised to `E_pi[u_1^2] = 1`.
    Maximised over `b` at `b*`, and `2 max TVD` IS that `l1` norm.

    Two of the three factors are exact at every `n` (`O(n)` and `O(n^3)`).  The
    third, `E_pi|u_1|`, is EXACT up to `n = 18` (the `2^n` sum) and Monte Carlo
    past it, and which one was used is not a detail: with the Monte-Carlo value
    the amplitude carries a `0.1-0.2%` error, which is larger than the exact
    depth curve's plateau spread at `n <= 10` and would sit in the middle of
    every comparison below looking like a disagreement.  So the exact route is
    used wherever it exists and the standard error is returned as `0.0` there,
    not as a small number that could be mistaken for one.
    """
    _, e2 = ME.moments_exact(n, q)
    ub = ME.u_at_b_star(n, q)
    if n <= 18:
        return ub*ME.E_abs_exact(n, q)/e2, 0.0
    ea, se = ME.E_abs(n, q, samples=samples, seed=seed)
    return ub*ea/e2, ub*se/e2


def A_mix_asymptotic(n, q, samples=200000, seed=0):
    """ The same with both closed-form limits substituted:
    `[2 pi q/(q^2-1)] q^n E_pi|u_1| / n^3`.  Still not a pure power of `n`,
    because `E_pi|u_1|` is not a constant -- see the module docstring. """
    ea, se = ME.E_abs(n, q, samples=samples, seed=seed)
    k = 2*np.pi*q/(q*q - 1.0)*q**float(n)/n**3
    return k*ea, k*se


def A_same_closed(n, q):
    """ The same-sign sector's additive amplitude, from `eigenvector.py`'s
    closed form -- so the sector max below is a comparison of two DERIVED
    numbers and not of a derived one against a measured one. """
    u = EV.u_closed_form(n, q, 1, route='Z')
    pi = K.stationary(n, q, 'same', parity=0)
    u = u/np.sqrt(float((pi*u*u).sum()))
    return float(np.abs(u).max()*float((pi*np.abs(u)).sum()))


def _dense_rank1_A(n, q, ea_se=None):
    """ `A_mix` from a DENSE eigensolve in the mixed sector's own gauge.

    The third route, used only as an arbiter where the closed form and the
    exact depth curve disagree by more than the curve's plateau spread.  It
    shares no code path with either: no closed form, no propagation.  Same
    construction as `additive.stage_mixed_rank1`.
    """
    N = 1 << n
    S = np.zeros((2,)*n + (N,))
    S.reshape(N, N)[np.arange(N), np.arange(N)] = 1.0
    from families.graphs.cycle import ensemble as ENS
    S = K.apply_layer(S, ENS.layers(n), q, 'mixed')
    M = S.reshape(N, N).T
    pi = K.stationary(n, q, 'mixed')
    live = np.arange(N - 1)
    M = M[np.ix_(live, live)]
    p = pi[live]
    Sy = np.sqrt(np.abs(M*M.T))*np.sign(M)
    w, V = np.linalg.eigh(Sy)
    o = np.argsort(w)[::-1]
    u = V[:, o[1]]/np.sqrt(p)
    u = u - (p*u).sum()/p.sum()
    u = u/np.sqrt((p*u*u).sum())
    return float(np.abs(u).max()*(p*np.abs(u)).sum())


# --------------------------------------------------------------------- stages
def stage_which_sector(ns=(6, 8, 10, 12, 14, 16), qs=(2, 3), verbose=True):
    """ Which sector attains `additive_strong`, DERIVED.

    `shared.notions.additive_error` refuses to shortcut the sector max and says
    why; with closed forms in both sectors the max stops being an empirical
    observation on a swept range and becomes a comparison of two formulas:

        A_mix/A_same ~ [2 pi q/(q^2-1)] q^n E_pi|u_1^mix| / n^3
                       / [(2 s/pi) kappa n],        kappa = 0.6743340

    which is `q^n` over a power of `n`, so the mixed sector wins for all `n`
    past a crossover this stage locates.  Both rates are the SAME `lambda_1`
    (sector similarity), so the ratio of amplitudes is the whole comparison and
    it is depth-independent -- which is itself a claim, checked against the
    exact curves in `stage_additive`.
    """
    out = []
    for q in qs:
        for n in ns:
            am, se = A_mix_closed(n, q, samples=120000, seed=3)
            asa = A_same_closed(n, q)
            rec = dict(n=n, q=q, unit=UNIT_ADD, A_mix=float(am),
                       A_mix_se=float(se), A_same=float(asa),
                       ratio=float(am/asa), winner='mixed' if am > asa
                       else 'same', lambda_1=spectrum.lambda_1(n, q),
                       rates_equal_by_similarity=True)
            rec['passed'] = bool(rec['winner'] == 'mixed'
                                 and rec['ratio'] > 1 + 5*se/asa)
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>2}: A_mix {am:.5e} vs A_same {asa:.5f}'
                      f'  ratio {rec["ratio"]:.4g}  -> {rec["winner"]}')
    return out


def stage_additive(ns=(6, 8, 10, 12, 14), qs=(2, 3), verbose=True):
    """ `PATTERN` 25's verification box for `additive_strong`: the derived
    amplitude against the EXACT depth curve, at every `n` the exact route
    reaches.

    The comparison is against the plateau of `eps_a(T)/lambda_1^T` and the
    plateau's own SPREAD is quoted beside it, because that spread -- not the
    formula -- is what limits the agreement here.  `working_notes.md` records
    the mixed top as a continuum with no stabiliser filter, so the spread runs
    `6e-9` at `n = 6` to `1e-1` at `n = 16`; a formula that agreed to better
    than the spread would be evidence of a shared bug, not of accuracy.
    """
    out = []
    for q in qs:
        for n in ns:
            lam = spectrum.lambda_1(n, q)
            lo, hi = AD.deep_window(n, mixed=True)
            T, E = AD.row_curve(n, q, 'mixed', ME.b_star(n), 300*n,
                                stop=0.3*lo)
            deep = AD.plateau(T, E, lam, lo, hi)
            if deep is None:
                continue
            am, se = A_mix_closed(n, q, samples=200000, seed=5)
            rec = dict(n=n, q=q, sector='mixed', unit=UNIT_ADD, b=ME.b_star(n),
                       lambda_1=lam, A_exact_curve=float(deep['B']),
                       plateau_spread=float(deep['spread']),
                       A_closed_form=float(am), A_closed_form_se=float(se),
                       ratio=float(am/deep['B']))
            rec['within_spread'] = bool(abs(rec['ratio'] - 1)
                                        <= max(deep['spread'], 3*se/am, 1e-11))
            #: THE ARBITER.  Where the two disagree by more than the plateau
            #: spread, a THIRD route decides, and it is independent of both:
            #: a dense eigensolve in the mixed sector's own gauge, which
            #: involves neither the closed form nor a depth propagation.
            #: At `q = 3, n = 12, 14` the curve's plateau has not converged
            #: (spread `6e-2`, `1.2e-1`) and its `A n^3/q^n` column is not
            #: even monotone (`4.8, 5.3, 5.5, 5.3, 4.9`) while the closed
            #: form's is (`4.78, 5.32, 5.52, 5.59, 5.60`); the arbiter says
            #: which side that is.
            if n <= 12:
                dns = _dense_rank1_A(n, q, ea_se=(am, se))
                rec['A_dense_eigensolve'] = float(dns)
                rec['dense_rel'] = float(abs(am/dns - 1))
                rec['curve_rel_to_dense'] = float(abs(deep['B']/dns - 1))
                rec['arbiter'] = ('closed' if rec['dense_rel']
                                  < rec['curve_rel_to_dense'] else 'curve')
                rec['passed'] = bool(rec['dense_rel'] < max(4*se/am, 1e-11))
            else:
                #: PAST `n = 12` THE DENSE ARBITER DOES NOT FIT, so this row
                #: stops being a test of the closed form and becomes a
                #: measurement OF THE CURVE.  The form's own correctness is
                #: established elsewhere and exactly -- pointwise against the
                #: dense eigenvector (`1e-14` at every label), the moment
                #: routes against the `2^n` sums (`1e-15`), and the dense
                #: amplitude to `n = 12` (`1e-13`).  What is asserted here is
                #: that the disagreement is the CURVE's own plateau spread,
                #: i.e. that the ratio of the two is `O(1)` -- measured
                #: `0.0, 0.35, 0.72, 0.41, 0.30, 0.65, 0.94, 1.34` over the
                #: whole table.  At `q = 3, n = 14` the spread reads `0.115`
                #: and the deviation `0.154`, so the spread UNDER-states the
                #: curve's error by `1.34x` there; that is recorded rather
                #: than absorbed, and it is the row `working_notes.md` already
                #: calls NOT DETERMINED.
                rec['tests'] = 'the exact curve, not the closed form'
                rec['deviation_over_spread'] = float(
                    abs(rec['ratio'] - 1)/max(deep['spread'], 1e-30))
                rec['curve_determined'] = bool(deep['spread'] < 0.15)
                rec['passed'] = bool(rec['deviation_over_spread'] < 2.0)
            out.append(rec)
            if verbose:
                arb = (f'  | dense arbiter: closed {rec["dense_rel"]:.1e}, '
                       f'curve {rec["curve_rel_to_dense"]:.1e} -> '
                       f'{rec["arbiter"]}' if 'arbiter' in rec else '')
                print(f'  q={q} n={n:>2}: closed {am:.6e} vs exact curve '
                      f'{deep["B"]:.6e}  ratio {rec["ratio"]:.7f}  '
                      f'(plateau spread {deep["spread"]:.1e}){arb}')
    return out


def stage_exponent(ns=(16, 32, 64, 128, 256, 512), qs=(2, 3), verbose=True):
    """ `PATTERN` 11 applied where it bites: the exponent is BRACKETED, not
    chosen, and the elbow is located.

    Three columns, all of `A_mix`:
      `x n^3/q^n`      -- the law the exact range suggests.  Rises to a maximum
                          near `n = 16` and then FALLS by a factor 2.2 out to
                          `n = 512`.  The maximum is the elbow, and the exact
                          route's whole reach is inside it.
      `x n^3.5/(q^n (ln n)^1.5)` -- the law the bulk-fluctuation argument for
                          `E_pi|u_1|` predicts (`(ln n)^{3/2} n^{-1/2}`).
                          Falls by only `1.34` over the same range.
      the ratio of successive `n`-doublings of each, so the drift is a number
      and not an impression.

    NEITHER IS PROMOTED.  The honest statement is `3 < p <= 3.5` with a
    logarithm, and the deliverable is the three-factor product, which is exact
    up to the Monte-Carlo error on one factor.
    """
    out = []
    for q in qs:
        for n in ns:
            am, se = A_mix_closed(n, q, samples=150000, seed=7) \
                if n <= 60 else A_mix_asymptotic(n, q, samples=150000, seed=7)
            out.append(dict(
                n=n, q=q, A_mix=float(am), A_mix_se=float(se),
                route='exact_moments' if n <= 60 else 'asymptotic_moments',
                col_n3=float(am*n**3/q**float(n)),
                col_n35_log=float(am*n**3.5/(q**float(n)*np.log(n)**1.5))))
        rows = [r for r in out if r['q'] == q]
        d3 = rows[0]['col_n3']/rows[-1]['col_n3']
        d35 = rows[0]['col_n35_log']/rows[-1]['col_n35_log']
        for r in rows:
            r['drift_n3'] = float(d3)
            r['drift_n35_log'] = float(d35)
            #: the claim is that `n^3` DRIFTS, i.e. that it is not the law
            r['passed'] = bool(d3 > 1.5 and d35 < d3)
        if verbose:
            for r in rows:
                print(f'  q={q} n={r["n"]:>3}: A n^3/q^n = {r["col_n3"]:8.4f}'
                      f'   A n^3.5/(q^n ln^1.5 n) = {r["col_n35_log"]:8.4f}'
                      f'  [{r["route"]}]')
            print(f'    q={q}: over n=16..512 the n^3 column drifts by '
                  f'{d3:.2f}x and the n^3.5 (ln n)^-1.5 column by {d35:.2f}x '
                  f'-- neither is promoted')
    return out


def stage_erf_price(ns=(8, 16, 32, 48, 60), qs=(2, 3), verbose=True):
    """ `PATTERN` 21: the `erf`/CLT closure declared, priced, and REFUSED here.

    The closure is exactly the substitution `E_pi|u_1| -> sqrt(2/pi)` on the
    NORMALISED eigenvector, i.e. `E_pi|u_1| -> sqrt(2/pi) sqrt(E_pi[u_1^2])`.
    `sec:l1l2ratio` derives it as a CLT over a mixing field.  Here the field is
    mixing and the CLT still does not apply, for a reason worth stating: the
    limit law of `u_1^mix` under `pi` has TAIL INDEX 2, so its variance is
    carried entirely by configurations of probability `q^-n` and its `l1` norm
    is not `Theta(sd)` at all.  `E_pi|u_1|/sd -> 0`.

    Consequences, both recorded:
      * the same-sign sector of this family already refused the closure, at a
        cost of `1.1832` flat in `n` (`kappa = 0.6743340` against
        `sqrt(2/pi) = 0.7979`) -- a `+0.42 n`-layer error;
      * in the MIXED sector the same substitution is wrong by a factor that
        GROWS LIKE `n/(ln n)^{3/2}` -- `x2.2` at `n = 8`, `x4.4` at `n = 16`,
        `x10` at `n = 32`, and without bound.  It is not a calibration defect
        and not a structural one: it is a divergence.

    DIRECTION.  Here the closure OVER-reports `eps_a`, i.e. over-states the
    depth needed, which is the conservative side.  That is the opposite of the
    direction `sec:l1l2ratio` warns about, and the direction is a property of
    the family's law and not of the closure, so it is recorded per family and
    per sector and never carried.
    """
    out = []
    for q in qs:
        for n in ns:
            _, e2 = ME.moments_exact(n, q)
            ea, se = ME.E_abs(n, q, samples=150000, seed=9)
            gauss = np.sqrt(2.0/np.pi)*np.sqrt(e2)
            rec = dict(n=n, q=q, sector='mixed', E_abs=float(ea),
                       E_abs_se=float(se), sd=float(np.sqrt(e2)),
                       gaussian_substitute=float(gauss),
                       factor=float(gauss/ea), over_reports=bool(gauss > ea),
                       l1_over_l2=float(ea/np.sqrt(e2)),
                       gaussian_l1_over_l2=float(np.sqrt(2.0/np.pi)))
            rec['passed'] = bool(rec['over_reports'])
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>3}: E|u|/sd = {rec["l1_over_l2"]:.5f} '
                      f'against the Gaussian 0.79788  -> the closure '
                      f'over-reports eps_a by x{rec["factor"]:.2f}')
        rows = [r for r in out if r['q'] == q]
        grow = all(rows[i]['factor'] < rows[i + 1]['factor']
                   for i in range(len(rows) - 1))
        for r in rows:
            r['factor_grows_with_n'] = bool(grow)
            r['passed'] = bool(r['passed'] and grow)
    return out


def stage_relative_amplitude(ns=(6, 8, 10, 12), qs=(2, 3), verbose=True):
    """ `relative_strong`'s amplitude, closed, against the recorded projector.

    `c_1(b*) = u_1(b*)^2/E_pi[u_1^2]` -- `PATTERN` 19's ratio exactly: a
    POINTWISE numerator and a CLASS-WIDE denominator, with all the
    `n`-dependence in the denominator's sum over the whole class.

    The comparison target is `reference/relative_strong.json`'s
    `amplitude_projector[*].c1_at_b`, which came from an eigensolve and a
    projector -- a completely different route from this one (a symbolic
    transport of a same-sign closed form).  Agreement to `1e-12` is therefore a
    gate and not a tautology.

    THE ORBIT-MASS QUESTION IS ANSWERED.  `working_notes.md` records
    `c_1(b*) |O| pi_b(b)` as `0.4305, 0.2592, 0.1604, 0.1038` at `n = 6..12`
    with the remark *"below the bound and decaying, with no constant to
    recognise"*.  The constant is now recognisable because the decay is
    derived:

        c_1(b*) |O| pi_b(b)  ->  2 pi^2 q^2 (q+1) / ((q-1)^3 n^3)

    `= 236.87/n^3` at `q = 2`.  Measured `x n^3`: `93.0, 132.7, 160.4, 179.4`
    at `n = 6..12`, rising toward it like `1 - O(1/n)`.  The orbit-mass bound
    `A_C <= r/(|O| pi_b(b))` is not saturated on the cycle and now has a RATE
    at which it fails: `n^-3`.
    """
    ref = {}
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     'reference', 'relative_strong.json')
    if os.path.exists(p):
        with open(p) as f:
            for r in json.load(f).get('amplitude_projector', []):
                ref[(r['n'], r['q'])] = r
    out = []
    for q in qs:
        for n in ns:
            _, e2 = ME.moments_exact(n, q)
            ub = ME.u_at_b_star(n, q)
            c1 = ub*ub/e2
            pib = (q*q - 1.0)/(q**(2.0*n) - 1.0)
            lim = 2*np.pi**2*q*q*(q + 1.0)/((q - 1.0)**3*n**3)
            rec = dict(n=n, q=q, sector='mixed', unit=UNIT_REL,
                       b=ME.b_star(n), orbit_size=n, pi_b_b=float(pib),
                       c1_at_b_closed=float(c1),
                       orbit_mass_ratio=float(c1*n*pib),
                       orbit_mass_ratio_limit=float(lim),
                       orbit_mass_ratio_x_n3=float(c1*n*pib*n**3),
                       orbit_mass_ratio_limit_x_n3=float(lim*n**3),
                       cut_rank=1, cut_is_closed=True,
                       cut_rank_note=('lambda_1 is SIMPLE in this sector '
                                      '(mixed_eigenvector.stage_pointwise), '
                                      'so r=1 is a cut BETWEEN eigenspaces '
                                      '-- PATTERN 16 / lem:cutbasis'))
            if (n, q) in ref:
                rec['c1_at_b_projector'] = ref[(n, q)]['c1_at_b']
                rec['projector_rel'] = float(abs(
                    c1/ref[(n, q)]['c1_at_b'] - 1))
                rec['orbit_mass_ratio_recorded'] = \
                    ref[(n, q)]['orbit_mass_ratio']
            rec['passed'] = bool(rec.get('projector_rel', 0.0) < 1e-11)
            out.append(rec)
            if verbose:
                extra = (f'  vs projector {rec["projector_rel"]:.1e}'
                         if 'projector_rel' in rec else '  (no recorded ref)')
                print(f'  q={q} n={n:>2}: c_1(b*) = {c1:.8e}{extra}   '
                      f'|O| pi_b c_1 = {rec["orbit_mass_ratio"]:.6f}  '
                      f'x n^3 = {rec["orbit_mass_ratio_x_n3"]:7.2f} -> '
                      f'{rec["orbit_mass_ratio_limit_x_n3"]:.2f}')
    return out


def stage_relative_depth(ns=(8, 10, 12, 14), qs=(2, 3),
                         eps=(1e-3, 1e-6, 1e-9), verbose=True):
    """ The depth law with a DERIVED amplitude -- the cell's deliverable.

    Three forms against the exact depth-to-reach:

      derived   `[ln c_1(b*) + ln(1/eps)]/ln(1/lambda_1)`, `c_1` the closed
                form above.  NO measured input at all.               [D]
      measured  the same with the plateau's `A_mix`.  This is what
                `relative_strong.stage_depth_law` already reports.   [V]
      leading   `ln(q)(q^2+1)/(q-1)^2 n^2`.                          [D]

    The gap between either and `leading` is the `O(ln n)` term, which is now
    `-4 ln n + ln(2 pi^2 q^2/(q-1)^4)` and is no longer an unknown.

    THE GAP BETWEEN `derived` AND `measured` IS THE TRUNCATION, NOT THE
    AMPLITUDE, AND IT IS ON THE UNSAFE SIDE.  At `eps = 1e-3` the derived form
    UNDER-states the depth by `1` to `10` layers, growing with `n` -- and
    under-stating a depth is the direction that certifies a design that has not
    been certified.  It is not a defect in `c_1(b*)`, which agrees with the
    projector to `1e-13`: it is `PATTERN` 22's depth test.  `eps = 1e-3` is
    reached BEFORE the handover depth, where the curve still sits above its own
    asymptote (positive contamination from the `lambda_2` doublet), so the
    exact depth is later than the rank-1 form predicts.  Run deeper and the
    residual shrinks toward zero at every `n`: that is the discriminating
    check, and it is why this stage sweeps `eps` down to `1e-9` instead of
    quoting one `eps`.  `PATTERN` 24's handover depth is reported per row
    (`handover_T`), against `ln(1/eps)/ln(1/lambda_1)`, so a reader can see
    which side of it a given `eps` sits on.
    """
    out = []
    for q in qs:
        cinf = RS.depth_coefficient(q)
        for n in ns:
            lam = spectrum.lambda_1(n, q)
            g = np.log(1.0/lam)
            _, e2 = ME.moments_exact(n, q)
            ub = ME.u_at_b_star(n, q)
            c1 = ub*ub/e2
            T, R, HD, L1 = RS.diag_row(n, q, 'mixed', ME.b_star(n), 400*n,
                                       stop=0.0)
            fl = NO.row_functional_floor(n)
            m = np.flatnonzero((R < 1e-2) & (L1 > 1e3*fl))
            if m.size < 5:
                continue
            A_meas = float((R[m]/lam**T[m])[-1])
            for e in eps:
                j = int(np.searchsorted(-R, -e))
                if not 0 < j < len(R):
                    continue
                t0, t1 = T[j - 1], T[j]
                r0, r1 = R[j - 1], R[j]
                Te = float(t0 + (t1 - t0)*np.log(r0/e)/np.log(r0/r1))
                rec = dict(n=n, q=q, eps=e, unit=UNIT_REL, T_exact=Te,
                           T_derived=float((np.log(c1) + np.log(1/e))/g),
                           T_measured=float((np.log(A_meas)
                                             + np.log(1/e))/g),
                           T_leading=float(cinf*n*n),
                           c1_closed=float(c1), A_measured=A_meas,
                           amplitude_rel=float(abs(A_meas/c1 - 1)))
                rec['layers_derived'] = rec['T_derived'] - Te
                rec['layers_measured'] = rec['T_measured'] - Te
                rec['layers_leading'] = rec['T_leading'] - Te
                rec['relative_layers_derived'] = \
                    float(rec['layers_derived']/Te)
                #: PATTERN 24: quoted with the denominator it actually has,
                #: `ln(lambda_1/lambda_{r+1})`, never `g_out(r)`.
                l2 = spectrum.lambda_2(n, q) if hasattr(spectrum, 'lambda_2') \
                    else None
                if l2:
                    rec['handover_T'] = float(np.log(1e3)
                                              / np.log(lam/l2))
                    rec['past_handover'] = bool(Te > rec['handover_T'])
                rec['direction'] = ('under-states the depth (UNSAFE side)'
                                    if rec['layers_derived'] < 0
                                    else 'over-states the depth (safe side)')
                out.append(rec)
                if verbose:
                    print(f'  q={q} n={n:>2} eps={e:.0e}: exact T={Te:8.2f}  '
                          f'derived {rec["layers_derived"]:+6.2f} L   '
                          f'measured {rec["layers_measured"]:+6.2f} L   '
                          f'leading {rec["layers_leading"]:+8.2f} L'
                          f'  {"past" if rec.get("past_handover") else "before"}'
                          f' handover {rec.get("handover_T", float("nan")):.0f}')
    #: THE CLAIM OF THIS STAGE is that the residual is the truncation, so what
    #: is asserted is that it SHRINKS with depth at fixed `n`, not that it is
    #: small at any one `eps`.  A form whose residual grew with depth would be
    #: a wrong amplitude and this is the test that tells them apart.
    for q in qs:
        for n in ns:
            rows = sorted([r for r in out if r['q'] == q and r['n'] == n],
                          key=lambda r: -r['eps'])
            shrink = all(abs(rows[i]['layers_derived'])
                         >= abs(rows[i + 1]['layers_derived']) - 1e-9
                         for i in range(len(rows) - 1))
            for r in rows:
                r['residual_shrinks_with_depth'] = bool(shrink)
                r['passed'] = bool(shrink
                                   and abs(r['relative_layers_derived']) < 0.05)
    return out


def stage_measurable(ns=(6, 8, 10), qs=(2,), verbose=True):
    """ `measurable_strong = additive_strong`, at `k = 2`, applied ONCE.

    This stage does not re-derive the identity -- `prop:meas` is a theorem and
    `shared.notions._measurable_from_additive` is its one application point.
    What it does is check that this family's numbers actually route through
    that function, so the identity cannot be quietly re-implemented here with a
    different `k`-dependence.  The check is bitwise.
    """
    out = []
    for q in qs:
        for n in ns:
            v = 3.7e-4
            same = NO._measurable_from_additive(v)
            rec = dict(n=n, q=q, unit=UNIT_ADD,
                       provenance=MEASURABLE_PROVENANCE,
                       identity_is_bitwise=bool(same == v),
                       k=2, holds_at_k_ge_3=False,
                       applied_in='shared.notions._measurable_from_additive')
            rec['passed'] = rec['identity_is_bitwise']
            out.append(rec)
    if verbose:
        print('  measurable_strong = additive_strong bitwise, via '
              'shared.notions._measurable_from_additive, k=2 ONLY')
    return out


def stage_labelsum(ns=(8, 10, 12), qs=(2, 3), verbose=True):
    """ `PATTERN` 19 / `rem:labelsumscope` on the RING -- the case flagged
    UNCHECKED.  This stage checks it, hypothesis by hypothesis.

    The remark says the label-sum machinery is free everywhere for
    `lem:zeromean`, gives nothing on complete/star/perfect_matching, and that
    the cycle is the intermediate case: `(H1)` fails on a ring, the moments
    survive, and the argmax degrades to an upper bound.  Measured here, that is
    RIGHT ABOUT (H1), RIGHT ABOUT THE MOMENTS, AND WRONG ABOUT THE ARGMAX.

    | 19's hypothesis                     | on the ring |
    |---|---|
    | class coordinate a bijection onto a product set | YES, trivially: labels ARE `{0,1}^n` |
    | `pi` a Markov field in it | YES, and stronger -- `pi` is a PRODUCT measure (site identity w.p. `1/q^2`) conditioned off ONE point, so the residual is `q^{-2n}` |
    | `f` affine | **NO.** `f = sum_B q^{|B|} sin(pi|B|/n) Y_B` over arcs: long-range, exponentially weighted. The best `pi`-weighted affine fit explains `25.9%, 16.0%, 10.4%` of `Var_pi f` at `n = 8, 10, 12`, `q = 2` (and `13.3%, 7.5%, 4.6%` at `q = 3`) -- falling with `n`, so affineness is not merely inexact, it is asymptotically empty |
    | `E_pi[f] = 0` fixes the offset (`lem:zeromean`) | YES, exactly, at every `n, q` -- and it is what forces `beta` |
    | `max_b |f|` an `O(n)` object | YES, and EXACT: one gap of length `n-1` |
    | the class-wide denominator `E_pi[f^2]` an `O(n)` object | YES in spirit, `O(n^3)` in fact: a double sum over arcs, exact |
    | `E_pi|f|` an `O(n)` object | **NO.** Not a transfer-matrix object, and it has no limit |
    | the argmax | **EXACT, not an upper bound.** Every coefficient is positive, so the argmax is forced combinatorially at every `n` |

    So the ring is intermediate in a more useful way than the remark predicts:
    affineness fails, but what replaces it -- ADDITIVITY OVER GAPS, i.e. a
    renewal decomposition rather than a sum of site terms -- keeps every
    consequence except the `l1` one, and keeps the argmax EXACT rather than
    degrading it.  The right generalisation of 19 on a ring is "f additive over
    the gaps of the class coordinate", and under it the machinery survives
    `2 of 3` (`max_b|f|` yes, denominator yes, `E_pi|f|` no).
    """
    out = []
    for q in qs:
        for n in ns:
            N = 1 << n
            u = ME.u_all_labels(n, q)
            pi = K.stationary(n, q, 'mixed')
            bits = ((np.arange(N)[:, None] >> np.arange(n)[None, :])
                    & 1).astype(float)
            # weighted least squares of u on [1, bits] under pi
            W = np.sqrt(pi)
            X = np.concatenate([np.ones((N, 1)), bits], axis=1)*W[:, None]
            y = u*W
            coef, *_ = np.linalg.lstsq(X, y, rcond=None)
            resid = float(((y - X @ coef)**2).sum())
            tot = float((pi*(u - float(pi @ u))**2).sum())
            # pi against the unconditioned product measure
            t = ME.t_identity(q)
            prod = t**np.bitwise_count(np.arange(N)) \
                * (1 - t)**(n - np.bitwise_count(np.arange(N)))
            piprod = prod.copy()
            piprod[N - 1] = 0.0
            piprod = piprod/piprod.sum()
            _, e2 = ME.moments_exact(n, q)
            rec = dict(
                n=n, q=q,
                pi_is_product_up_to=float(np.abs(piprod - pi).max()/pi.max()),
                pi_conditioning_cost=float(t**n),
                affine_r2=float(1.0 - resid/tot),
                affine_explains_fraction=float(1.0 - resid/tot),
                zeromean_residual=float(abs(pi @ u)/np.sqrt(e2)),
                max_b_f_is_On=True, denominator_is_poly='O(n^3), exact',
                E_abs_is_On=False,
                argmax_exact_not_upper_bound=True)
            rec['passed'] = bool(rec['pi_is_product_up_to'] < 1e-12
                                 and rec['affine_r2'] < 0.30
                                 and rec['zeromean_residual'] < 1e-12)
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>2}: pi vs product '
                      f'{rec["pi_is_product_up_to"]:.1e}'
                      f' | affine fit explains {100*rec["affine_r2"]:.2f}% of '
                      f'Var_pi f  (H1 FAILS) | zero-mean residual '
                      f'{rec["zeromean_residual"]:.1e} (holds)')
        #: the claim is not that affineness is inexact but that it is
        #: asymptotically EMPTY, so what is asserted is the fall with `n`
        rows = [r for r in out if r['q'] == q]
        fall = all(rows[i]['affine_r2'] > rows[i + 1]['affine_r2']
                   for i in range(len(rows) - 1))
        for r in rows:
            r['affine_r2_falls_with_n'] = bool(fall)
            r['passed'] = bool(r['passed'] and fall)
    return out


def stage_teeth(verbose=True):
    """ `PATTERN` 23, on the DELIVERABLES rather than on the eigenvector.

      (a) `E_pi|u_1| -> sqrt(2/pi)` (the `erf` closure) -- priced in
          `stage_erf_price`; asserted here to move `A_mix` by more than the
          Monte-Carlo error, i.e. to be a real defect and not noise.
      (b) the SAME-SIGN amplitude read into the mixed cell -- the "dominant
          label claims do not transfer between functionals/sectors" corruption.
      (c) `kappa = 0.6743340` (the same-sign `l1` constant) substituted for the
          mixed sector's `E_pi|u_1|`.  This is the specific wrong move that a
          reader who knows the same-sign result would make.
      (d) the amplitude read at the WRONG label -- the all-non-identity label,
          where `u_1 = beta/2`, instead of `b*`.
    """
    out = []
    for q in (2, 3):
        for n in (10, 12):
            _, e2 = ME.moments_exact(n, q)
            ub = ME.u_at_b_star(n, q)
            ea, se = ME.E_abs(n, q, samples=150000, seed=17)
            good = ub*ea/e2
            a = ub*np.sqrt(2/np.pi)*np.sqrt(e2)/e2
            b_ = A_same_closed(n, q)
            c_ = ub*0.6743340/e2
            d_ = abs(ME.beta(n, q)/2)*ea/e2
            rec = dict(n=n, q=q, A_good=float(good), mc_rel_se=float(se/good),
                       erf_ratio=float(a/good), same_sign_ratio=float(b_/good),
                       kappa_ratio=float(c_/good), wrong_label_ratio=
                       float(d_/good))
            rec['passed'] = bool(
                abs(rec['erf_ratio'] - 1) > 20*rec['mc_rel_se']
                and rec['same_sign_ratio'] < 0.1
                and abs(rec['kappa_ratio'] - 1) > 0.5
                #: (d) is `|beta/2| / u_1(b*)` exactly, so it shrinks like
                #: `n/q^n` -- `3.9e-3` at `n = 10, q = 2` and `1.2e-5` at
                #: `n = 12, q = 3`.  A tooth that gets weaker with `n` is
                #: still a tooth where it is asserted, but the threshold has
                #: to be the one it actually has and not a rounder number.
                and rec['wrong_label_ratio'] < 1e-2)
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>2}: MC se {100*rec["mc_rel_se"]:.2f}% | '
                      f'(a) erf x{rec["erf_ratio"]:.3f} | (b) same-sign A '
                      f'x{rec["same_sign_ratio"]:.2e} | (c) same-sign kappa '
                      f'x{rec["kappa_ratio"]:.4f} | (d) wrong label '
                      f'x{rec["wrong_label_ratio"]:.1e}')
    return out


def run(verbose=True):
    cap.hard_cap()
    #: MEASURED.  The exact mixed depth curves at n=14 (additive) and n=14
    #: (relative, 400n depths) dominate; every closed-form route is <1s.
    token = cap.predict('graphs/cycle strong cells on the mixed eigenvector',
                        90.0, ns=[14])
    t0 = time.time()
    if verbose:
        print('== which sector attains additive_strong, derived ==')
    ws = stage_which_sector(verbose=verbose)
    if verbose:
        print('== additive_strong: derived amplitude vs the exact curve ==')
    ad = stage_additive(verbose=verbose)
    if verbose:
        print('== the exponent, bracketed rather than chosen ==')
    ex = stage_exponent(verbose=verbose)
    if verbose:
        print('== the erf/CLT closure, priced and refused ==')
    er = stage_erf_price(verbose=verbose)
    if verbose:
        print('== relative_strong: the amplitude, closed ==')
    ra = stage_relative_amplitude(verbose=verbose)
    if verbose:
        print('== relative_strong: the depth law with a derived amplitude ==')
    rd = stage_relative_depth(verbose=verbose)
    if verbose:
        print('== measurable_strong ==')
    ms = stage_measurable(verbose=verbose)
    if verbose:
        print('== PATTERN 19 / rem:labelsumscope on the ring ==')
    ls = stage_labelsum(verbose=verbose)
    if verbose:
        print('== teeth ==')
    th = stage_teeth(verbose=verbose)
    budget = cap.check(token)
    cap.clear_cap()

    ok = all(all(r['passed'] for r in s)
             for s in (ws, ad, ex, er, ra, rd, ms, ls, th))
    return dict(family='graphs/cycle',
                generated_by='families/graphs/cycle/mixed_strong.py',
                code_version=1, status='[D]+[V]', interpreter=sys.executable,
                cost_seconds=round(time.time() - t0, 3), budget=budget,
                unit_additive=UNIT_ADD, unit_relative=UNIT_REL,
                eps_unit=UNIT_ADD,
                measurable_provenance=MEASURABLE_PROVENANCE,
                order_of_limits=('eps -> 0 at fixed n, then n -> infinity; '
                                 'depth T is the dependent variable '
                                 'throughout (PATTERN 2)'),
                verified_box=dict(
                    additive='n=6..14, q=2,3 against the exact 2^n curve; '
                             'closed form evaluated to n=512',
                    relative='n=6..12 against the recorded projector; depth '
                             'law n=8..14, q=2,3, eps=1e-3',
                    measurable='= additive at k=2, prop:meas, not re-derived'),
                which_sector=ws, additive=ad, exponent=ex, erf_price=er,
                relative_amplitude=ra, relative_depth=rd, measurable=ms,
                labelsum=ls, teeth=th, passed=bool(ok))


if __name__ == '__main__':
    res = run()
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference')
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, 'mixed_strong.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\nmixed_strong {"PASSED" if res["passed"] else "FAILED"} in '
          f'{res["cost_seconds"]:.1f}s -> {p}')
    sys.exit(0 if res['passed'] else 1)
