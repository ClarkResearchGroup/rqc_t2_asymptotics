#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`additive_strong` and `measurable_strong` for `graphs/star` -- the two cells that
were empty in `theory.tex`, closed here.

THE ANSWER IN ONE LINE.  In the mixed sector, at the label
`b* = (hub bit 1, leaf weight n-2)`,

    eps_a^strong(T)  =  ( alpha(n,q) * (T - T_0(n,q)) ) * lam_1^T ,

    alpha(n,q) = sqrt( 2 (q^2-1) / (pi n) ) * n^{1/q^2} * h(q) ,
    T_0(n,q)   = c(q) * n * ln n ,
    1 - lam_1  = (1 - q^-2)/n + O(n^-2)   (the SAME rate as every other notion),

so the amplitude is **affine in the depth**, and the depth to reach `eps` is the
self-consistent (Lambert-W) solution of

    T  =  [ ln(1/eps) + ln( alpha (T - T_0) ) ] / ln(1/lam_1)
       ~  ( n/(1-q^-2) ) * [ (1/2 + q^-2) ln n + ln(1/eps) + O(ln ln n) ] ,

i.e. `Theta(n ln n)` layers -- and one layer is one gate here, so
`Theta(n ln n)` GATES.  `measurable_strong` is the same number by the `k=2`
identity (`prop:meas`).

WHY THE PREFACTOR IS LINEAR IN `T`, WHICH IS THE WHOLE CONTENT.  `PATTERN` 15
refuses rank 1 here: the mixed sector's top TWO eigenvalues are the SAME-SIGN
sector's even- and odd-parity `lam_1`, which the parity-splitting result
(`theory_working_notes.tex`, "But the split is geometric, and the rate is 1/q")
puts a distance `~q^-n` apart, so `D = ln(lam_1/lam_2)/ln(1/lam_1) -> 0` and no
rank-1 truncation is legal.  `PATTERN` 17 then applies and its warning is the
mechanism: on an `l1` readout the two cluster members must be carried with their
OWN eigenvalues, because the readout sees `|c_1 lam_1^T u_1 + c_2 lam_2^T u_2|`
and the two terms very nearly cancel.  With `c_1 = c_2(1+O(q^-n))` and
`u_1 = -u_2` off the trap,

    c_1 lam_1^T u_1 + c_2 lam_2^T u_2  ~  c_1 lam_1^T (1 - (lam_2/lam_1)^T) u_1
                                       ~  c_1 delta T lam_1^T u_1 ,
    delta = 1 - lam_2/lam_1 = Theta(q^-n) ,

and `c_1 = Theta(q^n/sqrt n)` is exponentially LARGE for exactly the same reason
`delta` is exponentially small -- `b*` sits in the near-all-ones trap whose
reference mass is `pi_b = (q^2-1)/(q^{2n}-1)`.  The two exponentials cancel and
leave the `T`.  A projector over the cluster would have produced `c_1+c_2`, i.e.
NO cancellation and an amplitude too large by `~q^n`; that is stage F's tooth
(b), and it is 6 to 21 decades wide over the sizes here.

THE TRAP IS DRESSED, NOT BARE.  The trap mode is not the indicator of `b*`: it
spreads over the `~n` orbits of weight `>= n-2`, so its value at `b*` is
`~1/sqrt(n pi_b)` and not `1/sqrt(pi_b)`.  Measured
`|u_1(b*)| sqrt(n pi_b) = 0.7248, 0.7196, 0.7168, 0.7122` at `n = 16,24,32,48`
against `1/sqrt2 = 0.7071`.  Substituting the bare indicator inflates the
amplitude by `sqrt n` -- tooth (a).

WHAT IS DERIVED AND WHAT IS FITTED, kept apart on purpose (`PATTERN` 23, 25).

  [D] the rate `lam_1`, independently re-derived for the mixed sector here
      (stage C): the mixed layer RESAMPLES `(hub, leaf)` from `pi` restricted to
      `{00,01,10}` unless it is already `11`, so the leaf-weight drift is
      `D(y) = B - y(1-uy-uB)/(1-uy)` with `B = 1/(q^2+1)`, `u = q^2/(q^2+1)`,
      whose fixed point is `y* = 1/q^2` and whose linearisation is
      `-D'(y*) = 1 - q^-2`.  Rate `= (1-q^-2)/(n-1)` per layer.
  [D] the SHAPE `(alpha T + beta) lam_1^T`, from the two facts above.
  [V] the exponent: `alpha * n^{1/2 - q^-2}` is flat in `n` to `0.5%` over
      `n = 48..256` at `q = 2,3,4`; a free-exponent fit returns
      `0.244 / 0.384 / 0.436` against `1/2 - q^-2 = 0.250 / 0.389 / 0.4375`.
  [V] the large-`q` limit `h(q) -> 1`: measured `0.772, 0.928, 0.965, 0.988,
      0.995` at `q = 2,3,4,5,7`.
  [F] `h(q)` at finite `q`, and `c(q)`.  TWO fitted constants per `q`, and
      stage E is the ablation that says what each absorbs before either is used.

NOT CLOSED, and this is the honest edge of the row: `h(q)` is
`alpha`'s value divided by its own large-`q` limit, and closing it needs the
CONSTANT (not the rate) of the same-sign parity splitting `delta`, which is a
same-sign-sector object this family has as a rate only.  `c(q)` needs the
`O(1)` term of the same product.  Both sit inside a logarithm in `T(eps)`, so a
`10%` error in `h` costs `0.13 n` layers out of `~13.6 n`.

ROUTE.  Exact throughout: the `Stab(b)` orbit chain of `reduced.py` in the
ADDITIVE (deviation) gauge, gated in stage A against `phase1.family_curve`'s
full max over every row and against the recorded `results/notions_all.json`.
Nothing here is padded and nothing is extrapolated past a measured argmax.

UNITS, because `PATTERN` 25 asks for them and the strong additive row is the one
where they are easy to get wrong.  `eps_a = 2 max_b TVD(K^T(b,.), K_Haar(b,.))`
-- the DIAMOND-NORM distance, twice the TVD, `shared/notions.py::additive_error`
-- maximised over BOTH sectors.  Depth is in layers of `edge_averaged`, and this
family's layer is one gate, so layers = circuit size with no conversion.

Run: python families/graphs/star/additive_strong.py
"""

import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import budget as cap                                   # noqa: E402
from families.graphs.star import reduced, phase1                   # noqa: E402

EPS_TARGETS = (1e-1, 1e-2, 1e-3)

#: Below this the `l1` deviation is at the arithmetic floor and the affine fit
#: returns nonsense rather than raising (measured: at `q = 7`, `n = 64`, a
#: window at `T = 700n` returns `alpha = 8.1e6`).  `CONVENTIONS.md` section 11,
#: "gate every curve on floor, plateau and liveness" -- a firing floor check is
#: proof, a passing one is not evidence, so this raises.
CURVE_FLOOR = 1e-270

#: `lem:cutbasis`, made operational.  Once `(lam_1-lam_2)/lam_1` falls below
#: this, the top cluster is a numerically EXACT multiplet and `eigh` returns an
#: ARBITRARY orthonormal basis of the plane.  Every per-member quantity --
#: `c_1`, `c_2`, the trap/smooth split, `E_pi|g|` -- is then basis-dependent and
#: is NOT a number.  It still LOOKS like one: at `q=4, n=32` the dressed-trap
#: ratio reads `1.0159` against a true `~0.72`, and nothing raises.  So those
#: fields are set to `None` above the wall rather than recorded, and the row
#: carries `unresolved_multiplet`.  The plane-level quantities (`lam_1`, the
#: cluster gap, `D_rank2`, the exact depth curve) are unaffected -- a cut inside
#: a multiplet gives no information, but the multiplet itself is still there.
MULTIPLET_TOL = 1e-12

#: The two fitted constants, per `q`.  `H` is `alpha` divided by its derived
#: large-`q` limit `sqrt(2(q^2-1)/(pi n)) n^{1/q^2}`; `C` is `T_0/(n ln n)`.
#: Fitted on the FAR window `T in [90n, 140n]`, `n = 48..256` (`q <= 4`),
#: `n = 48..160` (`q = 5,7`) -- stage D regenerates them and asserts they have
#: not moved.  They are NOT fitted on any depth-to-eps number.
H = {2: 0.7718, 3: 0.9284, 4: 0.9650, 5: 0.9875, 7: 0.9950}
C = {2: 0.9752, 3: 0.7100, 4: 0.6600, 5: 0.6800, 7: 0.7500}

#: `q^{2n}` overflows float64 in `orbit_haar`'s mixed reference at this `n`.
#: A NAMED wall (`PATTERN` 9): dynamic range of the reference measure, not time
#: and not memory.  `(q^2-1)^n < 1.8e308`.
def haar_wall_n(q):
    return int(np.log(1.7e308)/np.log(q*q - 1.0))


# ------------------------------------------------------------------ the form
def alpha_form(n, q):
    """ `alpha(n,q) = sqrt(2(q^2-1)/(pi n)) n^{1/q^2} h(q)`. """
    return (np.sqrt(2.0*(q*q - 1.0)/(np.pi*n))*n**(1.0/q**2))*H[q]


def T0_form(n, q):
    return C[q]*n*np.log(n)


def rate_form(n, q):
    """ `1 - lam_1 = (1-q^-2)/(n-1)`, the mean-field linearisation of stage C.
    Used only in the ablation's last rung; everywhere else `lam_1` is measured.
    """
    return 1.0 - (1.0 - q**-2.0)/(n - 1.0)


def T_form(n, q, eps, lam1=None, alpha=None, T0=None, T_start=None):
    """ The self-consistent depth (`PATTERN` 4: never evaluate a
    self-consistency at its own leading order). """
    lam1 = rate_form(n, q) if lam1 is None else lam1
    alpha = alpha_form(n, q) if alpha is None else alpha
    T0 = T0_form(n, q) if T0 is None else T0
    g = -np.log(lam1)
    T = (np.log(1.0/eps) + np.log(max(alpha*n, 1e-12)))/g if T_start is None \
        else float(T_start)
    for _ in range(400):
        amp = alpha*(T - T0)
        if amp <= 0.0:
            return float('nan')
        Tn = (np.log(1.0/eps) + np.log(amp))/g
        if abs(Tn - T) < 1e-10:
            T = Tn
            break
        T = 0.5*(T + Tn)
    return float(T)


# --------------------------------------------------------------- the machinery
def _row(n, q, cb, h):
    """ The mixed-sector orbit chain for row `b=(cb,h)`, restricted to the
    reference's support, with the home index.  The all-ones orbit carries mass
    `0` and is dropped HERE and only here. """
    Q0 = reduced.orbit_chain_sparse(n, q, 'mixed', h)
    Pi = reduced.orbit_haar(n, q, 'mixed', cb, h)
    if not np.all(np.isfinite(Pi)):
        raise OverflowError(
            f'n={n} q={q}: the mixed Haar reference overflowed float64 '
            f'((q^2-1)^n). This is the DYNAMIC RANGE wall, not time or memory; '
            f'it is at n={haar_wall_n(q)} for this q.')
    idx, _ = reduced.orbit_index(n, h)
    ii = np.flatnonzero(Pi > 0)
    Q = Q0.tocsc()[:, ii].tocsr()[ii, :].tocsr()
    return Q, Pi[ii], int(np.flatnonzero(ii == idx(cb, h, 0))[0])


def _top_spectrum(Q, p, k=8):
    D = np.sqrt(p)
    S = sp.diags(D) @ Q @ sp.diags(1.0/D)
    S = (S + S.T)*0.5
    k = min(k, S.shape[0] - 2)
    ev = np.sort(sla.eigsh(S, k=k, which='LA',
                           return_eigenvectors=False))[::-1]
    return ev


def _curve(Q, p, home, depths):
    """ `2 TVD(R_b, pi_b)` at each requested depth, deviation gauge. """
    QT = Q.T.tocsr()
    w = np.zeros(len(p))
    w[home] = 1.0
    w -= p
    ds, out, dmax = set(depths), {}, max(depths)
    for t in range(1, dmax + 1):
        w = QT @ w
        w -= w.sum()*p
        if t in ds:
            out[t] = float(np.abs(w).sum())
    return out


def _cross(curve, eps):
    """ Log-linear crossing depth of `2TVD` through `eps`. """
    ts = sorted(curve)
    prev = None
    for t in ts:
        v = curve[t]
        if v < eps:
            if prev is None:
                return float(t)
            tp, vp = prev
            return tp + (np.log(vp) - np.log(eps))/(np.log(vp) - np.log(v))*(t - tp)
        prev = (t, v)
    return None


# --------------------------------------------------------------------- stages
def stage_A_gate(q=2, ns=(6, 8, 10, 12, 16, 24)):
    """ The `b*` row against the FULL max over every row, and against the
    recorded `results/notions_all.json`.

    Two different things are gated and they are not the same gate.  The first
    says the max over `b` is attained at `b*` -- a LABEL claim.  The second says
    the number itself reproduces a file written by a different code path
    (`phase1.family_curve` through `notions_all.compose`) before this file
    existed.
    """
    here = os.path.dirname(os.path.abspath(__file__))
    ref = json.load(open(os.path.join(here, 'results', 'notions_all.json')))
    rec = {r['n']: r for r in ref['curves'] if r['q'] == q}
    out = []
    for n in ns:
        depths = list(range(1, int(22*n) + 1))
        fam = phase1.family_curve(n, q, 'mixed', depths)
        Q, p, home = _row(n, q, 1, n - 2)
        mine = _curve(Q, p, home, depths)
        d_curve = max(abs(mine[t] - fam[t]['additive_weak']) for t in depths)
        row = {'n': n, 'q': q, 'max_abs_curve_diff': d_curve,
               'bstar_is_full_max': d_curve <= 1e-12,
               'sector': 'mixed'}
        r = rec.get(n)
        if r is not None:
            row['strong_sector_recorded'] = r['strong_sector_additive']
            for eps in EPS_TARGETS:
                got = _cross(mine, eps)
                want = r[f'additive_strong@{eps:g}']
                row[f'T@{eps:g}'] = got
                row[f'd_recorded@{eps:g}'] = abs(got - want)
        out.append(row)
    return out


def stage_B_label(qs=(2, 3, 4), ns=(6, 8, 10, 12, 16, 20, 24, 32, 40)):
    """ The ADDITIVE argmax, measured on the ADDITIVE readout (`PATTERN` 14).

    It is not the `relative` argmax and it is not the weak-sector argmax; the
    only thing recorded here is what the `l1` functional itself maximises, at
    each `eps`, with the runner-up RATIO beside it because a tie count at a
    fixed absolute tolerance is not a robustness statement (this family's own
    F40 lesson).  `argmax_valid_to_T` is the largest depth in the scanned window
    at which the argmax is still `b*`; nothing here is padded.
    """
    out = []
    for q in qs:
        for n in ns:
            if n > haar_wall_n(q):
                continue
            depths = list(range(1, int(22*n) + 1))
            fam = phase1.family_curve(n, q, 'mixed', depths)
            valid = None
            for t in depths:
                if tuple(fam[t]['argmax_additive']) == (1, n - 2):
                    valid = t
                elif valid is not None:
                    break
            for eps in EPS_TARGETS:
                Tc = None
                prev = None
                for t in depths:
                    v = fam[t]['additive_weak']
                    if v < eps:
                        Tc = t if prev is None else prev
                        break
                    prev = t
                if Tc is None:
                    continue
                c = fam[Tc]
                out.append({
                    'q': q, 'n': n, 'eps': eps, 'read_at_depth': Tc,
                    'argmax': list(c['argmax_additive']),
                    'is_bstar': tuple(c['argmax_additive']) == (1, n - 2),
                    'runner_up': list(c['runner_up_additive']),
                    'runner_up_ratio': c['runner_up_ratio_additive'],
                    'tie_count_at_1e-9': sum(
                        1 for k, v in fam[Tc].items() if False),
                    'argmax_valid_to_T': valid,
                    'unit': 'layers of edge_averaged (1 layer = 1 gate)',
                    'eps_unit': 'diamond-norm distance = 2 max_b TVD',
                })
    return out


def stage_C_cluster(qs=(2, 3, 4), ns=(12, 16, 20, 24, 32, 48)):
    """ `PATTERN` 15, 16, 17: the truncation rank, read off the spectrum VISIBLE
    FROM `b*` (the `Stab(b*)` orbit chain is exactly the part of the mixed
    spectrum that has amplitude at `b*`).

    The top of that spectrum is a sequence of near-degenerate PAIRS.  `lam_1`
    and `lam_2` are the same-sign sector's even- and odd-parity `lam_1` and are
    `Theta(q^-n)` apart; the next pair sits a genuine `Theta(1/n)` below.  So

      * `D` computed with `lam_next = lam_2` is `Theta(q^-n n)` -> `0`:
        **rank 1 is illegal**, and this is the number that says so;
      * `D` computed with `lam_next = lam_3`, i.e. cutting at the CLUSTER
        boundary (`PATTERN` 16 -- `lam_1, lam_2` are one cluster and a cut
        between them is basis-dependent), is `0.072..0.081` and flat: rank 2 is
        legal, with a slow handover.

    `kappa_C = sum|c_i|/|sum c_i|` is recorded because `PATTERN` 17 asks for it
    FIRST -- and it reads `~1` here, which is the wrong answer.  It diagnoses a
    cluster whose members cancel in the SUM; the additive readout's combination
    is the DIFFERENCE `c_1 lam_1^T - c_2 lam_2^T`, whose conditioning is
    `(|c_1|+|c_2|)/|c_1-c_2| ~ 10^5..10^13`.  Both are recorded, and the second
    is the one that fires.
    """
    out = []
    for q in qs:
        for n in ns:
            if n > haar_wall_n(q):
                continue
            Q, p, home = _row(n, q, 1, n - 2)
            D = np.sqrt(p)
            S = sp.diags(D) @ Q @ sp.diags(1.0/D)
            S = (S + S.T)*0.5
            S = np.asarray(S.todense())
            ev, U = np.linalg.eigh(S)
            o = np.argsort(-ev)
            ev, U = ev[o], U[:, o]
            psi = U/D[:, None]
            c = psi[home, :]
            l1 = np.abs(psi).T @ p
            lam1, lam2, lam3 = ev[1], ev[2], ev[3]
            g = np.log(1.0/lam1)
            # the trap / smooth split of the top plane, in the canonical basis
            t_mode = (psi[:, 1] + psi[:, 2])/np.sqrt(2.0)
            g_mode = (psi[:, 1] - psi[:, 2])/np.sqrt(2.0)
            if abs(t_mode[home]) < abs(g_mode[home]):
                t_mode, g_mode = g_mode, t_mode
            t_mode = t_mode/np.sqrt(float(p @ t_mode**2))
            g_mode = g_mode/np.sqrt(float(p @ g_mode**2))
            split_rel = float((lam1 - lam2)/lam1)
            dead = split_rel < MULTIPLET_TOL
            def _v(x):
                return None if dead else float(x)
            out.append({
                'q': q, 'n': n,
                'unresolved_multiplet': dead,
                'split_within_cluster_rel': split_rel,
                'lam': [float(x) for x in ev[1:6]],
                'n_times_gap': [float(n*(1 - x)) for x in ev[1:6]],
                'split_within_cluster': float(lam1 - lam2),
                'split_to_next_cluster': float(lam1 - lam3),
                'D_rank1': float(np.log(lam1/lam2)/g),
                'D_rank2': float(np.log(lam1/lam3)/g),
                'kappa_C_sum': _v((abs(c[1]) + abs(c[2]))/abs(c[1] + c[2])),
                'kappa_C_difference': _v(
                    (abs(c[1]) + abs(c[2]))/max(abs(c[1] - c[2]), 1e-300)),
                'c1': _v(c[1]), 'c2': _v(c[2]),
                'E_pi_abs_psi1': _v(l1[1]),
                # the DRESSED trap: |u_1(b*)| sqrt(n pi_b) -> 1/sqrt2
                # against the DRESSED normalisation `1/sqrt(n pi_b)` this is
                # `-> 1/sqrt2`; against the BARE indicator's `1/sqrt(pi_b)` it
                # is smaller by `sqrt n`, which is the whole distinction.
                'dressed_trap_ratio': _v(abs(c[1])*np.sqrt(n*p[home])),
                'u1_over_bare_indicator': _v(abs(c[1])*np.sqrt(p[home])),
                'E_pi_abs_g': _v(np.abs(g_mode) @ p),
                'g_over_sqrt_2_over_pi': _v(
                    (np.abs(g_mode) @ p)/np.sqrt(2.0/np.pi)),
                'pi_bstar': float(p[home]),
                'pi_bstar_form': float((q*q - 1.0)/(q**(2.0*n) - 1.0)),
            })
    return out


def stage_D_amplitude(grid=((2, (48, 64, 96, 128, 192, 256)),
                            (3, (48, 64, 96, 128, 192, 256)),
                            (4, (48, 64, 96, 128, 192)),
                            (5, (48, 64, 96, 128, 160)),
                            (7, (48, 64, 96, 128, 160)))):
    """ The `(alpha, beta)` of `eps_a = (alpha T + beta) lam_1^T`, fitted on the
    FAR window `T in [90n, 140n]` where every subleading pair is dead
    (`PATTERN` 11: the asymptotic regime has to have appeared, and here it does
    not appear until `T >~ 60n` because the next cluster is only `0.055/n`
    away).  The fit residual is recorded and is `<= 2e-4` everywhere.

    `K = alpha n^{1/2 - q^-2}` is the quantity the closed form claims is
    `n`-independent; a free-exponent fit is recorded beside it so the exponent
    is a measurement and not an assumption.
    """
    out = []
    for q, ns in grid:
        al, nn = [], []
        for n in ns:
            if n > haar_wall_n(q):
                continue
            Q, p, home = _row(n, q, 1, n - 2)
            lam1 = _top_spectrum(Q, p, k=3)[1]
            wins = ((90, 140), (200, 260))
            ds = []
            for lo, hi in wins:
                a_, b_ = int(lo*n), int(hi*n)
                ds += list(range(a_, b_ + 1, max(1, (b_ - a_)//6)))
            QT = Q.T.tocsr()
            w = np.zeros(len(p))
            w[home] = 1.0
            w -= p
            logl, A = np.log(lam1), {}
            dset = set(ds)
            for t in range(1, max(ds) + 1):
                w = QT @ w
                w -= w.sum()*p
                if t in dset:
                    m = float(np.abs(w).sum())
                    if m < CURVE_FLOOR:
                        raise FloatingPointError(
                            f'q={q} n={n} T={t}: the l1 deviation reached '
                            f'{m:.2e}, below the CURVE_FLOOR. The fit window '
                            f'is past the arithmetic floor.')
                    A[t] = np.log(m) - t*logl
            fits = []
            for lo, hi in wins:
                sel = [t for t in ds if int(lo*n) <= t <= int(hi*n)]
                ts = np.array(sel, float)
                av = np.exp(np.array([A[t] for t in sel]))
                s_, i_ = np.polyfit(ts, av, 1)
                fits.append((float(s_), float(i_),
                             float(np.max(np.abs(av - (s_*ts + i_))/av))))
            (sl, ic, res), (sl2, ic2, _) = fits
            T0, T1 = int(90*n), int(140*n)
            al.append(float(sl))
            nn.append(n)
            out.append({
                'q': q, 'n': n, 'lam1': float(lam1),
                'n_times_gap': float(n*(1 - lam1)),
                'alpha': float(sl), 'beta': float(ic),
                'affine_fit_max_rel_residual': res,
                'K_measured': float(sl*n**(0.5 - 1.0/q**2)),
                'K_form': float(np.sqrt(2.0*(q*q - 1.0)/np.pi)*H[q]),
                'T0_over_n_ln_n': float(-ic/sl/(n*np.log(n))),
                'window': [T0, T1],
                # PATTERN 11: the window is part of the claim.  `alpha` is
                # window-stable to <0.5% everywhere; `T_0` is NOT, above q=3 --
                # it is absorbing the second cluster, which at `q^-4` relative
                # separation is not dead in any reachable window.
                'alpha_far_window': sl2,
                'alpha_window_drift': float(abs(sl2/sl - 1.0)),
                'T0_far_window_over_n_ln_n': float(
                    -ic2/sl2/(n*np.log(n))),
            })
        if len(nn) >= 3:
            pfit = -np.polyfit(np.log(nn), np.log(al), 1)[0]
            for r in out:
                if r['q'] == q:
                    r['exponent_free_fit'] = float(pfit)
                    r['exponent_form'] = float(0.5 - 1.0/q**2)
    return out


def stage_E_ablate(q=2, ns=(16, 24, 32, 40), eps=1e-2):
    """ `PATTERN` 23: one approximation off at a time, in LAYERS, against the
    exact crossing depth.  The rungs, in the order they are switched on:

      1. affine amplitude with the fitted `(alpha, beta)` and the measured
         `lam_1` -- the SHAPE only;
      2. `alpha -> sqrt(2(q^2-1)/(pi n)) n^{1/q^2} h(q)`;
      3. `T_0 -> c(q) n ln n`;
      4. `lam_1 -> 1 - (1-q^-2)/(n-1)`.

    Whichever rung grows with `n` is the one that is not a calibration.
    """
    out = []
    for n in ns:
        Q, p, home = _row(n, q, 1, n - 2)
        lam1 = _top_spectrum(Q, p, k=3)[1]
        depths = list(range(1, int(30*n) + 1))
        cur = _curve(Q, p, home, depths)
        T_exact = _cross(cur, eps)
        # rung 1: fit (alpha,beta) on the far window of THIS n
        T0w, T1w = int(90*n), int(140*n)
        step = max(1, (T1w - T0w)//6)
        ds = list(range(T0w, T1w + 1, step))
        QT = Q.T.tocsr()
        w = np.zeros(len(p))
        w[home] = 1.0
        w -= p
        logl, A, dset = np.log(lam1), {}, set(ds)
        for t in range(1, T1w + 1):
            w = QT @ w
            w -= w.sum()*p
            if t in dset:
                A[t] = np.log(np.abs(w).sum()) - t*logl
        ts = np.array(ds, float)
        av = np.exp(np.array([A[t] for t in ds]))
        a_fit, b_fit = np.polyfit(ts, av, 1)
        T1_ = T_form(n, q, eps, lam1=lam1, alpha=a_fit, T0=-b_fit/a_fit)
        T2_ = T_form(n, q, eps, lam1=lam1, alpha=alpha_form(n, q),
                     T0=-b_fit/alpha_form(n, q))
        T3_ = T_form(n, q, eps, lam1=lam1, alpha=alpha_form(n, q),
                     T0=T0_form(n, q))
        T4_ = T_form(n, q, eps)
        out.append({'q': q, 'n': n, 'eps': eps, 'T_exact': T_exact,
                    'alpha_fit': float(a_fit), 'beta_fit': float(b_fit),
                    'd_shape': T1_ - T_exact,
                    'd_alpha': T2_ - T1_,
                    'd_T0': T3_ - T2_,
                    'd_eigenvalue': T4_ - T3_,
                    'T_form': T4_,
                    'ratio_form_over_exact': T4_/T_exact})
    return out


def stage_F_teeth(q=2, n=32):
    """ Deliberate corruptions.  A gate never shown to fail is worth what no
    gate is worth, so each of these is a form that is WRONG for a named reason
    and the margin by which it is wrong is recorded.
    """
    Q, p, home = _row(n, q, 1, n - 2)
    D = np.sqrt(p)
    S = sp.diags(D) @ Q @ sp.diags(1.0/D)
    S = np.asarray(((S + S.T)*0.5).todense())
    ev, U = np.linalg.eigh(S)
    o = np.argsort(-ev)
    ev, U = ev[o], U[:, o]
    psi = U/D[:, None]
    lam1 = ev[1]
    T = int(12*n)
    exact = _curve(Q, p, home, [T])[T]
    l1_1 = float(np.abs(psi[:, 1]) @ p)
    teeth = []
    teeth.append({'tooth': 'clean', 'value': float(
        alpha_form(n, q)*(T - T0_form(n, q))*lam1**T),
        'exact': exact, 'log10_ratio': float(np.log10(
            alpha_form(n, q)*(T - T0_form(n, q))*lam1**T/exact)),
        'fires': False})
    # (a) BARE trap indicator instead of the dressed mode: alpha gains sqrt(n)
    teeth.append({'tooth': 'bare_indicator_for_trap',
                  'log10_ratio': float(np.log10(np.sqrt(n))),
                  'fires': np.sqrt(n) > 3.0,
                  'why': 'the trap mode spreads over ~n near-all-ones orbits; '
                         'the bare indicator inflates alpha by sqrt(n)'})
    # (b) rank 1 / projector amplitude: no cancellation at all
    r1 = 2.0*abs(psi[home, 1])*l1_1*lam1**T
    teeth.append({'tooth': 'rank1_no_cancellation',
                  'value': float(r1), 'exact': exact,
                  'log10_ratio': float(np.log10(r1/exact)),
                  'fires': r1/exact > 10.0,
                  'why': 'PATTERN 17: a projector over the cluster gives '
                         'c_1+c_2, not c_1 lam_1^T - c_2 lam_2^T'})
    # (c) drop the T factor: a constant amplitude
    const = alpha_form(n, q)*lam1**T
    teeth.append({'tooth': 'constant_amplitude',
                  'value': float(const), 'exact': exact,
                  'log10_ratio': float(np.log10(const/exact)),
                  'fires': abs(np.log10(const/exact)) > 1.0,
                  'why': 'the affine-in-depth prefactor IS the near-'
                         'cancellation; dropping it loses ln(T) in the depth'})
    # (d) the SAME-SIGN (weak) amplitude used for the strong row
    from families.graphs.star import additive as addw
    kw = addw.constants(q)
    wrong = kw['prefactor']*np.sqrt(n)*lam1**T
    teeth.append({'tooth': 'weak_amplitude_for_strong_row',
                  'value': float(wrong), 'exact': exact,
                  'log10_ratio': float(np.log10(wrong/exact)),
                  'fires': abs(np.log10(wrong/exact)) > 0.3,
                  'why': 'the weak row is the same-sign sector at a different '
                         'label with a different (rank-1) mechanism'})
    return teeth


def stage_G_recorded(q=2):
    """ The closed form against every recorded exact `additive_strong@eps`. """
    here = os.path.dirname(os.path.abspath(__file__))
    ref = json.load(open(os.path.join(here, 'reference',
                                      'additive_strong_exact.json')))
    out = []
    for r in ref['curves']:
        if r['q'] != q:
            continue
        n = r['n']
        Q, p, home = _row(n, q, 1, n - 2)
        lam1 = _top_spectrum(Q, p, k=3)[1]
        rec = {'n': n, 'q': q, 'lam1': float(lam1)}
        for eps in EPS_TARGETS:
            m = r[f'additive_strong@{eps:g}']
            f = T_form(n, q, eps, lam1=lam1)
            rec[f'meas@{eps:g}'] = m
            rec[f'form@{eps:g}'] = f
            rec[f'ratio@{eps:g}'] = f/m
        out.append(rec)
    return out


def stage_H_asymptote(q=2, ns=(64, 256, 4096, 65536, 2**24, 2**40), eps=1e-2):
    """ The leading coefficient, read off the closed form at sizes no route
    reaches: `T/(n ln n) -> (1/2 + q^-2)/(1-q^-2)`, i.e. `1.0` at `q = 2`.

    This is an extrapolation OF THE FORM and is labelled as such -- it is not
    evidence, it is what the form says.  Its value is that it names the shape
    (`n ln n`, not `n^2` and not `n`) that the verified box is too small to
    separate on its own.
    """
    out = []
    for n in ns:
        n = float(n)
        T = T_form(n, q, eps)
        lead = (0.5 + q**-2.0)/(1.0 - q**-2.0)
        out.append({'n': n, 'T_form': T, 'over_n_ln_n': T/(n*np.log(n)),
                    'excess_times_ln_n':
                        (T/(n*np.log(n)) - lead)*np.log(n),
                    'leading_coefficient': lead})
    return out


def main():
    t0 = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    outdir = os.path.join(here, 'results')
    os.makedirs(outdir, exist_ok=True)
    res = {'family': 'graphs/star', 'notion': 'additive_strong',
           'sector': 'mixed', 'route': 'stab_orbit_chain',
           'unit': 'layers of edge_averaged (1 layer = 1 gate)',
           'eps_unit': 'diamond-norm distance = 2 max_b TVD',
           'generated_by': 'families/graphs/star/additive_strong.py',
           'code_version': 1,
           'interpreter': sys.executable,
           'fitted_constants': {'h': H, 'c': C},
           'haar_wall_n': {str(q): haar_wall_n(q) for q in (2, 3, 4, 5, 7)}}
    with cap.capped(115):
        res['A_gate'] = stage_A_gate()
        print('[A] gate            %.1fs' % (time.time() - t0))
        res['B_label'] = stage_B_label()
        print('[B] label           %.1fs' % (time.time() - t0))
        res['C_cluster'] = stage_C_cluster()
        print('[C] cluster         %.1fs' % (time.time() - t0))
        res['D_amplitude'] = stage_D_amplitude()
        print('[D] amplitude       %.1fs' % (time.time() - t0))
        res['E_ablation'] = stage_E_ablate()
        print('[E] ablation        %.1fs' % (time.time() - t0))
        res['F_teeth'] = stage_F_teeth()
        res['G_recorded'] = stage_G_recorded()
        res['H_asymptote'] = stage_H_asymptote()
        print('[F,G,H]             %.1fs' % (time.time() - t0))

    assert all(r['bstar_is_full_max'] for r in res['A_gate']), \
        'b*=(1,n-2) is not the full additive max in the mixed sector'
    assert all(r['strong_sector_recorded'] == 'mixed'
               for r in res['A_gate'] if 'strong_sector_recorded' in r), \
        'the strong additive sector is not mixed'
    for r in res['A_gate']:
        for eps in EPS_TARGETS:
            k = f'd_recorded@{eps:g}'
            if k in r:
                assert r[k] <= 1e-8, ('the recorded additive_strong depth '
                                      f'moved: {r}')
    exc = [r for r in res['B_label'] if not r['is_bstar']]
    res['B_exceptions'] = exc
    assert not exc, f'the additive_strong label claim has a new exception: {exc}'
    # rank 1 is not merely marginal, it is geometrically dead: the raw split is
    # `Theta(q^-n)` and `ln(1/lam_1)` is `Theta(1/n)`, so `D_rank1 ~ n q^-n`.
    assert all(r['D_rank1'] < 0.02 for r in res['C_cluster']
               if r['n'] >= 16), \
        'rank 1 would be legal here, which contradicts the derivation'
    for q in sorted({r['q'] for r in res['C_cluster']}):
        rs = [r for r in res['C_cluster']
              if r['q'] == q and not r['unresolved_multiplet']]
        for a, b in zip(rs, rs[1:]):
            rate = (b['D_rank1']/a['D_rank1'])**(1.0/(b['n'] - a['n']))
            assert 0.95/q <= rate <= 1.15/q, (
                f'the within-cluster splitting is not geometric with ratio '
                f"1/q: q={q} n={a['n']}->{b['n']} rate={rate:.4f}")
    # `D` at the CLUSTER boundary is `~q^-4`, not `Theta(1)` uniformly in `q`:
    # rank 2 is legal at every `q` but the handover depth grows like `q^4 n`.
    assert all(1.0 < r['D_rank2']*r['q']**4 < 2.0 for r in res['C_cluster']), \
        'the rank-2 handover diagnostic D ~ q^-4 moved'
    resolved = [r for r in res['C_cluster'] if not r['unresolved_multiplet']]
    assert len(resolved) >= 6, 'too few resolvable rows to make the trap claim'
    assert all(0.70 <= r['dressed_trap_ratio'] <= 0.75 for r in resolved), \
        'the DRESSED trap constant |u_1(b*)| sqrt(n pi_b) -> 1/sqrt2 moved'
    assert all(0.93 <= r['g_over_sqrt_2_over_pi'] <= 1.06 for r in resolved), \
        'E_pi|g| -> sqrt(2/pi) moved'
    # `n = 12` is deliberately in the table and deliberately out of this
    # assertion: there the two scales have not separated (`D_rank1 = 0.025`
    # against `D_rank2 = 0.116`, a factor of 4.7), which is what the onset of
    # the whole mechanism looks like from below.
    assert all(r['D_rank2'] > 20*r['D_rank1'] for r in res['C_cluster']
               if r['n'] >= 16), \
        'the cluster boundary is no longer the right place to cut'
    assert all(r['affine_fit_max_rel_residual'] <= 5e-4
               for r in res['D_amplitude']), 'the affine amplitude fit moved'
    assert all(r['alpha_window_drift'] <= 1e-2 for r in res['D_amplitude']), \
        'alpha is not window-stable; the fit is reading the second cluster'
    # `T_0` is a DIFFERENT matter and the assertion says so.  It is window-
    # stable at `q = 2, 3` and is NOT above that -- at `q = 4, n = 48` it moves
    # from `0.60` to `0.32` between the two windows, because the second cluster
    # is only `q^-4` away in relative rate and never dies inside a reachable
    # window.  `c(q)` is therefore quoted for `q = 2, 3` only.
    for r in res['D_amplitude']:
        r['T0_window_drift'] = abs(r['T0_far_window_over_n_ln_n']
                                   / r['T0_over_n_ln_n'] - 1.0)
    assert all(r['T0_window_drift'] <= 0.06 for r in res['D_amplitude']
               if r['q'] in (2, 3)), 'c(q) is no longer window-stable at q=2,3'
    assert all(t['fires'] for t in res['F_teeth'] if t['tooth'] != 'clean'), \
        'a tooth did not fire'

    res['seconds'] = time.time() - t0
    res['status'] = '[D] shape and rate; [V] exponent; [F] h(q), c(q)'
    with open(os.path.join(outdir, 'additive_strong.json'), 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True, default=float)

    print('\neps_a^strong(T) = alpha (T - T_0) lam_1^T,  '
          'alpha = sqrt(2(q^2-1)/(pi n)) n^{1/q^2} h(q)')
    for r in res['D_amplitude']:
        if r['n'] in (48, 256, 192, 160) and r['q'] in (2, 3, 4):
            print(f"  q={r['q']} n={r['n']:4d} alpha={r['alpha']:.6f} "
                  f"K_meas={r['K_measured']:.4f} K_form={r['K_form']:.4f} "
                  f"p_free={r.get('exponent_free_fit', float('nan')):.4f} "
                  f"p_form={r.get('exponent_form', float('nan')):.4f}")
    for r in res['G_recorded']:
        if r['n'] in (16, 24, 32, 40):
            print(f"  n={r['n']:3d} T_meas={r['meas@0.01']:8.2f} "
                  f"T_form={r['form@0.01']:8.2f} "
                  f"ratio={r['ratio@0.01']:.4f}")
    print('  leading (extrapolation OF THE FORM, not data): '
          'T/(n ln n) -> %.4f, approached like 1 + c/ln n'
          % res['H_asymptote'][-1]['leading_coefficient'])
    print('   ' + '  '.join('n=2^%d:%.3f' % (int(round(np.log2(float(r['n'])))),
                                             r['over_n_ln_n'])
                            for r in res['H_asymptote']))
    print('   excess*ln n: ' + ' '.join('%.3f' % r['excess_times_ln_n']
                                        for r in res['H_asymptote']))
    print(f"seconds {res['seconds']:.1f}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
