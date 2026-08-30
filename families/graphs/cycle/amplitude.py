#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` 2.5 and 2.7 for `graphs/cycle`: the amplitude at the dominant
label, and the momentum selection rule that makes rank 1 work where the
spectrum says it should not.

THE SELECTION RULE, which is the structural finding here.  The all-zeros label
is invariant under the ring's rotations, so it has **zero overlap with every
eigenvector carrying non-zero total momentum**.  In `spectrum.py`'s coordinates
an eigenvector is labelled by its excitation set `W` (`|W|` even), and

    c_i(all-zeros) != 0   only if   W is invariant under k -> -k.

Measured: the coefficients of the non-invariant eigenvalues come back at `1e-31`
to `1e-26` -- exact zeros at the size of the eigensolve's own residual -- while
the invariant ones are `O(1)`.  `stage_selection` asserts this as a mass balance
rather than eyeballing it.

WHY IT MATTERS, and it is the reason §0.3's third case does not read correctly
on this family.  `lambda_2` (multiplicity 4) is the `W = {pi +- pi/n, pi +-
3pi/n}` mixed pair, which carries momentum `+- 2pi/n`, so **`c_2(a*) = 0
exactly**.  The first mode the dominant label can see is `W = {pi +- 3pi/n}` at
`lambda = 1 - 2[1 - 2c cos(3pi/n)]/n`.  So the truncation error is governed not
by `g_out(1)` but by

    g_eff(n) = 1 - lambda_visible/lambda_1   =   2 g_out(1) + O(g_out^2)

-- twice §0.3's number, and still `Theta(n^-3)`.

**So the continuum is not escaped, only deferred, and the honest statement has
two halves that must travel together:** rank 1 is empirically sufficient over
`n = 7..12` at the depths a deliverable is quoted at, and it is *asymptotically*
vacuous, because the handover depth is `Theta(n^4)` against a depth-to-reach of
`Theta(n log n)`.  The `n^4` is `ln(R_1/eta)/g_eff` with `R_1 ~ (4/3)^n/(2 a
n^2)` exponential in `n` (the deviation's total mass is `1/pi(0) - 1`, and
`pi(0) ~ 2(3/4)^n` at `q = 2`), so `ln R_1 = Theta(n)` and `1/g_eff =
Theta(n^3)`.  The measured crossover is near `n = 12`-`13`: at `n = 10` the
handover is `69` against `T(1e-1) = 77`; at `n = 14` it is `175` against `132`.
Quoting only the first half would be the §0.3 error in the other direction.

THE EXTRAPOLATION USES CLOSED-FORM RATIOS AND FITS ONLY AMPLITUDES.  The plateau
value `eps(T)/lambda_1^T` is contaminated by exactly the visible modes above, and
their *rates* are known in closed form, so the fit has no free exponent -- it
solves a linear least squares for `A` and three coefficients against
`A + sum_j B_j rho_j^T`.  Validated against the dense eigendecomposition on the
overlap `n = 6, 8, 10, 12`: agreement `3.5e-9` to `5.3e-7` relative.  Without it,
reading `A` off the last plateau point is wrong by `9e-4` at `n = 18` and
getting worse, because the plateau spread grows with `n` -- which is the same
`g_eff -> 0` fact seen from the curve side.

WHAT IS `[F]` AND WHAT IS REFUTED.  `A(n) = a n^2 + O(1)` with, at `q = 2`,
`a = 0.04503 +- 0.00005` -- fitted, `n = 8..18`.  The candidate closed form
`10c/(9 pi^2)` reproduces `q = 2` to `3e-5` relative and **is refuted at `q = 3`,
where it is wrong by a factor of 3**.  Recorded as a refuted approach rather than
deleted (`PATTERN.md` 3.3): a one-`q` coincidence at five significant figures is
exactly the kind of thing that gets adopted.
"""

import itertools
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
from shared import budget as cap                                   # noqa: E402
from families.graphs.cycle import ensemble                         # noqa: E402
from families.graphs.cycle import spectrum                         # noqa: E402


def visible_ratios(n, q, j=(1, 2, 3)):
    """ `lambda/lambda_1` for the first few modes the all-zeros label can see:
    `W = {pi +- (2j+1) pi/n}`, zero total momentum, `|W| = 2`. """
    c = q/(q*q + 1.0)
    lam = spectrum.lambda_1(n, q)
    return [(1.0 - 2*(1.0 - 2*c*np.cos((2*i + 1)*np.pi/n))/n)/lam for i in j]


def g_eff(n, q):
    """ The gap that actually governs the truncation at the dominant label --
    twice `g_out(1)` to leading order, and NOT `g_out(1)`. """
    return 1.0 - visible_ratios(n, q, (1,))[0]


def symmetric_eigenvalues(n, q, parity):
    """ Eigenvalues whose excitation set `W` is invariant under `k -> -k`.

    These are the only ones the all-zeros label can have weight on.  Built by
    enumeration rather than by a formula so that the selection rule is being
    tested and not assumed.
    """
    bc = spectrum.boundary_condition(n, parity)
    eps = spectrum.levels(n, q, bc)
    theta = (2*np.pi*np.arange(n)/n if bc == 'periodic'
             else (2*np.arange(n) + 1)*np.pi/n)
    # partner of mode k under theta -> -theta (mod 2 pi)
    partner = {}
    for i in range(n):
        d = np.abs((-theta[i] - theta) % (2*np.pi))
        d = np.minimum(d, 2*np.pi - d)
        partner[i] = int(np.argmin(d))
    orbits = []
    seen = set()
    for i in range(n):
        if i in seen:
            continue
        o = {i, partner[i]}
        seen |= o
        orbits.append(sorted(o))
    out = set()
    for r in range(len(orbits) + 1):
        for pick in itertools.combinations(range(len(orbits)), r):
            W = [k for p in pick for k in orbits[p]]
            if len(W) % 2:
                continue
            out.add(round(1.0 - eps[W].sum(), 12))
    return out


def stage_selection(ns=(6, 8, 10, 12), q=2, verbose=True):
    """ Assert the selection rule as a MASS BALANCE, not by inspection. """
    rows = []
    for n in ns:
        idx = np.where((np.bitwise_count(np.arange(1 << n, dtype=np.int64))
                        & 1) == 0)[0]
        B = spectrum.dense_kernel(n, q, 'same')[np.ix_(idx, idx)]
        Sm = np.sign(B)*np.sqrt(np.maximum(B*B.T, 0.0))
        ev, V = np.linalg.eigh((Sm + Sm.T)/2)
        pi = K.stationary(n, q, 'same', 0)[idx]
        b0 = int(np.where(idx == 0)[0][0])
        c = V[b0, :]**2/pi[b0]

        sym = symmetric_eigenvalues(n, q, 0)

        def is_sym(lam):
            return any(abs(lam - s) < 1e-9 for s in sym)

        keep = np.array([is_sym(x) for x in ev])
        forbidden = float(c[~keep].sum())
        allowed = float(c[keep].sum())
        A = float(c[np.argmin(np.abs(ev - spectrum.lambda_1(n, q)))])
        # lambda_2's coefficient, which the selection rule says is exactly 0
        c2 = float(c[np.abs(ev - spectrum.lambda_2(n, q)) < 1e-9].sum())
        rows.append(dict(n=n, q=q, forbidden_mass=forbidden,
                         allowed_mass=allowed, c_lambda1=A, c_lambda2=c2,
                         total=float(c.sum()), inv_pi0=float(1.0/pi[b0]),
                         passed=bool(forbidden < 1e-20 and c2 < 1e-20)))
        if verbose:
            r = rows[-1]
            print(f'  n={n:>2} c_1(0)={A:.9f}  c_2(0)={c2:.2e}  '
                  f'mass on momentum-carrying modes {forbidden:.2e}  '
                  f'total {r["total"]:.4f} vs 1/pi(0)-1 '
                  f'{r["inv_pi0"] - 1:.4f}  '
                  f'{"ok" if r["passed"] else "FAIL"}')
    return rows


def amplitude(n, q, lo=1e-4, hi=1e-1):
    """ `A = c_1(all-zeros)` by single-row propagation plus a fit whose RATES
    are closed form and whose amplitudes are the only free parameters. """
    pi = K.stationary(n, q, 'same', 0)
    S = -pi.reshape((2,)*n + (1,)).copy()
    S.reshape(1 << n, 1)[0, 0] += 1.0
    g = ensemble.layers(n)
    lam = spectrum.lambda_1(n, q)
    rhos = visible_ratios(n, q)
    Ts, a = [], []
    Tmax = int(np.ceil((np.log(0.05*n*n) - np.log(lo))/(-np.log(lam)))) + 2
    for T in range(1, Tmax + 1):
        S = K.apply_layer(S, g, q, 'same')
        f = S.reshape(1 << n)
        f -= f.sum()*pi                            # reproject, every step
        e = abs(f[0]/pi[0])
        if lo <= e <= hi:
            a.append(e/lam**T)
            Ts.append(T)
    if len(a) < 8:
        raise RuntimeError(f'window too short at n={n}')
    a = np.array(a)
    Ts = np.array(Ts, float)
    M = np.vstack([np.ones_like(Ts)] + [r**Ts for r in rhos]).T
    A = float(np.linalg.lstsq(M, a, rcond=None)[0][0])
    return dict(n=n, q=q, A=A, A_plateau=float(a[-1]),
                plateau_spread=float(a.max()/a.min()),
                T_lo=int(Ts[0]), T_hi=int(Ts[-1]))


def stage_amplitude(ns=tuple(range(6, 19)), q=2, verbose=True):
    rows = []
    for n in ns:
        t0 = time.time()
        r = amplitude(n, q)
        r['seconds'] = round(time.time() - t0, 2)
        r['A_over_n2'] = r['A']/n**2
        r['g_eff'] = g_eff(n, q)
        r['g_out_1'] = spectrum.g_out_1(n, q)
        rows.append(r)
        if verbose:
            print(f'  n={n:>2} A={r["A"]:>13.8f}  A/n^2={r["A_over_n2"]:.8f}  '
                  f'plateau alone={r["A_plateau"]:.8f} (spread '
                  f'{r["plateau_spread"]:.6f})  g_eff/g_out(1)='
                  f'{r["g_eff"]/r["g_out_1"]:.4f}  [{r["seconds"]}s]')
    return rows


def stage_teeth(q=2, verbose=True):
    """ Break the extrapolation on purpose (`PATTERN.md` rule 15).

    `wrong_rates` uses `lambda_2/lambda_1` as the contamination rate -- the
    number §0.3 and §A G3 tell you to use, and the one the selection rule says
    is NOT present.  If the fit were insensitive to its own rates, this would
    make no difference and the closed-form rates would be decoration.
    """
    rows = []
    exact = {6: 1.5475781, 8: 2.8082380, 10: 4.4292725, 12: 6.4106056}
    for n in (6, 8, 10, 12):
        good = amplitude(n, q)['A']
        pi = K.stationary(n, q, 'same', 0)
        S = -pi.reshape((2,)*n + (1,)).copy()
        S.reshape(1 << n, 1)[0, 0] += 1.0
        g = ensemble.layers(n)
        lam = spectrum.lambda_1(n, q)
        bad_rho = [spectrum.lambda_2(n, q)/lam]
        Ts, a = [], []
        for T in range(1, int(np.ceil((np.log(0.05*n*n) + 9.2)
                                      / (-np.log(lam)))) + 2):
            S = K.apply_layer(S, g, q, 'same')
            f = S.reshape(1 << n)
            f -= f.sum()*pi
            e = abs(f[0]/pi[0])
            if 1e-4 <= e <= 1e-1:
                a.append(e/lam**T)
                Ts.append(T)
        a = np.array(a)
        Ts = np.array(Ts, float)
        M = np.vstack([np.ones_like(Ts)] + [r**Ts for r in bad_rho]).T
        bad = float(np.linalg.lstsq(M, a, rcond=None)[0][0])
        rows.append(dict(n=n, q=q, exact=exact[n], good=good, wrong_rates=bad,
                         good_rel=abs(good - exact[n])/exact[n],
                         wrong_rel=abs(bad - exact[n])/exact[n]))
        if verbose:
            r = rows[-1]
            print(f'  n={n:>2} exact {exact[n]:.7f} | closed-form rates '
                  f'{good:.7f} (rel {r["good_rel"]:.1e}) | lambda_2 as the '
                  f'rate {bad:.7f} (rel {r["wrong_rel"]:.1e})')
    return rows


def run(verbose=True):
    cap.hard_cap()
    #: MEASURED: 8 s for the selection stage (four dense eigensolves to n=12)
    #: plus ~35 s for the amplitude sweep to n=18, which is dominated by n=18.
    token = cap.predict('graphs/cycle amplitude', 90.0, ns=list(range(6, 19)))
    t0 = time.time()
    if verbose:
        print('== the momentum selection rule at the all-zeros label ==')
    sel = stage_selection(verbose=verbose)
    if verbose:
        print('== teeth: refit with the rate the playbook would have used ==')
    teeth = stage_teeth(verbose=verbose)
    if verbose:
        print('== A(n) = c_1(all-zeros), q = 2 ==')
    amp2 = stage_amplitude(verbose=verbose)
    if verbose:
        print('== A(n), q = 3 -- the ablation on the candidate closed form ==')
    amp3 = stage_amplitude(ns=tuple(range(6, 17)), q=3, verbose=verbose)
    budget = cap.check(token)
    cap.clear_cap()
    # The tooth's margin GROWS with n and that growth is the finding, not a
    # single threshold: at n=6 the contamination the wrong rate mismodels is
    # itself tiny (9.0e-7 against 2.2e-8), while at n=12 it is 2.2e-4 against
    # 1.3e-7.  So the gate is "worse at every n, and worse by >100x somewhere",
    # not "worse by >100x at every n" -- which is the criterion this file
    # failed on its first run, correctly, for the wrong reason.
    margin = max(t['wrong_rel']/t['good_rel'] for t in teeth)
    ok = (all(r['passed'] for r in sel)
          and all(r['good_rel'] < 1e-5 for r in teeth)
          and all(t['wrong_rel'] > t['good_rel'] for t in teeth)
          and margin > 100.0)
    return dict(family='graphs/cycle', sector='same',
                generated_by='families/graphs/cycle/amplitude.py',
                code_version=1, interpreter=sys.executable,
                cost_seconds=round(time.time() - t0, 3), budget=budget,
                selection=sel, teeth=teeth, amplitude_q2=amp2,
                amplitude_q3=amp3, teeth_margin=float(margin),
                passed=bool(ok))


if __name__ == '__main__':
    res = run()
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference')
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, 'amplitude.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\namplitude {"PASSED" if res["passed"] else "FAILED"} in '
          f'{res["cost_seconds"]:.1f}s -> {p}')
    sys.exit(0 if res['passed'] else 1)
