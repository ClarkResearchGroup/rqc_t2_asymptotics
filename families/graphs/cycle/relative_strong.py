#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` section D for `graphs/cycle`: `relative_strong`.

WHY THIS IS A PHASE LIST HERE AND NOT A HOLE.  Section D's obstruction is that
the label step is a max over `4^n` PAIRS, with no dominant-pair theorem for any
family, so the reach is capped by a memory wall.  Half A removes it on this
family: `LAYER_RULE = edge_averaged` means one Haar gate per layer i.i.d. across
depth, which is the hypothesis of the gate-rule corollary of the Gram-collapse
lemma in `theory/convergence_reductions.tex` -- `Phi^T` is PSD at every `T`,
so the global pair max sits on a DIAGONAL, unconditionally in `n`, `q` and `T`,
odd depths included.  The `4^n` pair max is then a `2^n` diagonal max, and
section D reduces to `relative_weak` with a max over the two sectors.

  * `stage_collapse` ASSERTS that, both sectors, rather than assuming it;
  * `stage_collapse_teeth` shows the assertion can fail, on
    `tests/witness.py`'s COE ensemble, which is not a cell of this grid.

WHICH SECTOR, AND THIS IS THE ANSWER.  The MIXED sector attains the maximum at
every depth and every `n` measured, by `4.6` to `17.6` nats -- so
`relative_strong` on the cycle is a mixed-sector quantity and the same-sign
work (`curve.py`, `eigenvector.py`) enters only as the loser of a max.

WHERE IT STOPS, STATED UP FRONT SO NOTHING BELOW READS AS MORE THAN IT IS.
The RATE is derived: the two sectors' kernels are similar (`PATTERN.md` A/G2),
so `lambda_1` is `spectrum.py`'s closed form in the mixed sector too.  The
AMPLITUDE is not, and it is not for a reason that is now a theorem rather than
a gap in this file:

  * `graphs/complete`'s constant-free amplitude `A = 1/(|O| pi_b(b))` comes from
    the Theorist's orbit-mass bound `A_C <= r/(|O| pi_b(b))` being SATURATED,
    which needs every mode of the top cluster to be `G`-invariant.  He measured
    which families saturate it: `complete -> 1`, `star -> 1`, **`cycle -> 0`**,
    `path -> 0`.  This file measures the same ratio independently and confirms:
    `A |O| pi_b(b)` runs `0.431, 0.259, 0.160, 0.104` over `n = 6, 8, 10, 12` at
    `q = 2` -- below the bound, and DECAYING, so there is no constant to
    recognise.
  * the object that would supply it is the mixed sector's dominant
    eigenvector, which this family does not have, and `PATTERN.md` 2.5 forbids
    transporting the same-sign one through the sector similarity
    (`cond(m^{(x)n}) = 2.618^n`).  No number in this file does that.

So the deliverable here is the DEPTH LAW at leading order, which is derived, and
the amplitude as a measurement with its range.  `stage_depth_law` quotes both
and reports the residual of the leading term in layers rather than hiding it.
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
_TESTS = os.path.join(_ROOT, 'tests')
if _TESTS not in sys.path:
    sys.path.insert(0, _TESTS)

from shared import budget as cap                                   # noqa: E402
from shared import kernels as K                                    # noqa: E402
from shared import notions as NO                                   # noqa: E402
from families.graphs.cycle import ensemble                         # noqa: E402
from families.graphs.cycle import spectrum                         # noqa: E402
from families.graphs.cycle import phase0                           # noqa: E402
from families.graphs.cycle.additive import orbit_id, _ties         # noqa: E402

UNIT = 'eps_r^strong = max over sectors, label pairs of |K^T(b,a)/pi_b(a) - 1|'


# ------------------------------------------------------- half A, with teeth
def _pair_and_diagonal(Kt, H):
    """ `(global pair max, global diagonal max)` on a square label kernel.

    The mixed sector's all-ones row is INCLUDED, not excluded (`PATTERN.md`
    0.6 item 5): its Haar reference is `delta_b`, it contributes `|1 - 1| = 0`,
    and it is what makes the pair multiset agree with the generalized Choi
    spectrum.  Including it exercises the reference at the one label a closed
    form is most likely to get wrong; the caller asserts the zero.
    """
    val, col, at, ties = NO.pair_functional(Kt, H, reference='closed_form')
    N = Kt.shape[0]
    rows = np.arange(N)
    sup = H[rows, rows] > 0
    diag = np.zeros(N)
    diag[sup] = np.abs(Kt[rows, rows][sup]/H[rows, rows][sup] - 1.0)
    b = int(np.argmax(val))
    return (float(val.max()), float(diag.max()), b, int(col[b]), int(ties[b]),
            float(at[b]), val, diag)


def stage_collapse(verbose=True):
    """ Half A, asserted on this family in BOTH sectors, at every depth parity.

    Not re-derived and not merely believed.  The brief that commissioned this
    file records the collapse as a theorem for `edge_averaged` and as already
    measured on this family; what is added here is the assertion, in code, on
    the object this file then uses -- including the ODD depths, where a
    palindrome argument would not reach, and the MIXED sector, where
    `PATTERN.md` 0.2's riders say the collapse genuinely fails for other layer
    rules.
    """
    out = []
    for (n, q, depths) in ((4, 2, (1, 2, 3, 4, 5, 6, 8)),
                           (6, 2, (1, 2, 3, 4, 5, 7)),
                           (8, 2, (1, 2, 3, 5)),
                           (10, 2, (1, 2, 3)),
                           (4, 3, (1, 2, 3, 5)),
                           (6, 3, (1, 2, 3))):
        for sector in ('same', 'mixed'):
            H = K.haar_kernel(n, q, sector)
            for T in depths:
                Kt = phase0.production_kernel(n, q, sector, depth=T)
                p, d, b, col, ties, at, val, diag = _pair_and_diagonal(Kt, H)
                rec = dict(n=n, q=q, sector=sector, T=T, pair_max=p,
                           diag_max=d, ratio=float(p/d) if d > 0 else None,
                           residual=float(p - d), argmax_b=b,
                           argmax_col=col, on_diagonal=bool(col == b),
                           tie_count_labels=ties,
                           pi_argmax_over_pi_max=at, unit=UNIT)
                if sector == 'mixed':
                    rec['all_ones_row_contributes'] = float(val[-1])
                    assert val[-1] <= 8*NO.row_functional_floor(n), (
                        f'the mixed all-ones row contributes {val[-1]:.2e}: '
                        f'its Haar reference is not delta_b')
                out.append(rec)
                assert abs(p - d) <= 8*np.finfo(float).eps*max(p, 1.0), (
                    f'the global pair max is NOT on the diagonal at n={n} '
                    f'q={q} {sector} T={T}: {p} vs {d}')
            if verbose:
                sel = [r for r in out if r['n'] == n and r['q'] == q
                       and r['sector'] == sector]
                print(f'  n={n} q={q} {sector:>5}: pair/diagonal = 1 to the '
                      f'last bit at T={list(depths)}, residual max '
                      f'{max(abs(r["residual"]) for r in sel):.1e}')
    return out


def stage_collapse_teeth(verbose=True):
    """ The negative control: `tests/witness.py`, `n = 3`, COE gate, odd `T`.

    A gate never seen to fail has not been shown to be a gate (`PATTERN.md`
    0.8 rule 4).  Neither of Phase 0b's standing corruptions is live against
    THIS gate -- a wrong layer rule on this connectivity is still PSD, and the
    `pi`-symmetrised ratio matrix is symmetric under reversibility so a
    transposed applier moves the pair max by exactly zero.  The corruption has
    to break the hypothesis the theorem uses, which is PSD of `Phi^T`; the COE
    witness at odd depth does exactly that and is not a cell of this grid.
    """
    import witness                                                 # noqa: E402
    out = []
    G = witness.symmetric_gate(n=3)
    for sector in ('same', 'mixed'):
        H = witness.haar_label_kernel(sector, n=3)
        for T in (4, 5, 6, 7):
            Kt = witness.moment_kernel(T, sector, n=3, G=G)
            p, d, b, col, ties, at, val, diag = _pair_and_diagonal(Kt, H)
            r = float(p/d) if d > 0 else float('nan')
            out.append(dict(ensemble='witness/COE', n=3, sector=sector, T=T,
                            pair_max=p, diag_max=d, ratio=r,
                            fired=bool(r > 1 + 1e-9)))
            if verbose:
                print(f'  witness COE n=3 {sector:>5} T={T}: pair/diagonal = '
                      f'{r:.6f}  '
                      f'{"FIRES" if r > 1 + 1e-9 else "(collapse holds)"}')
    fired = [r for r in out if r['fired']]
    assert fired, ('the collapse gate did not fire on the witness ensemble: '
                   'it is inert, and half A is uncertified here')
    return out


# ------------------------------------------------- half B, which diagonal
def diag_row(n, q, sector, b, tmax, stop=1e-9, parity=None):
    """ `|K^T(b,b)/pi_b(b) - 1|` for one row, deviation gauge, reprojected.

    Also returns the HEADROOM `|w(b)| / (||w||_1 eps_mach)` and the `l1` norm
    itself, because the two walls are different and only one of them moves.  The readout is a
    single entry of a vector whose norm starts at `1` and whose reference mass
    is `pi_b(b) ~ q^{-2n}` in the mixed sector, so the quantity being read sits
    `2n ln q` nats below the vector's own scale -- the correctness audit's
    class 2, arriving on a propagation rather than on an eigensolve.  It is
    recorded per depth rather than assumed away.

    MEASURED, AND IT IS NOT WHAT THE SHAPE OF THE WORRY SUGGESTS: the headroom
    is FLAT IN DEPTH -- `4.6e10` at `n = 16` at every depth from `T = 60` to
    `T = 1233` -- because `|w(b)|` and `||w||_1` decay at the same rate.  So
    the depth wall is set by `||w||_1` reaching the row-functional floor and
    not by the ratio degrading, and the loop stops on the former.
    """
    N = 1 << n
    if sector == 'same':
        pi = K.stationary(n, q, 'same',
                          (int(bin(b).count('1')) & 1) if parity is None
                          else parity)
    else:
        pi = K.stationary(n, q, 'mixed')
    S = np.zeros((2,)*n)
    f = S.reshape(-1)
    f[:] = -pi
    f[b] += 1.0
    gs = ensemble.layers(n)
    T, R, HD, L1 = [], [], [], []
    for t in range(1, tmax + 1):
        S = K.apply_layer(S, gs, q, sector)
        f = S.reshape(-1)
        f -= f.sum()*pi
        r = abs(f[b])/pi[b]
        one = float(np.abs(f).sum())
        T.append(t)
        R.append(r)
        L1.append(one)
        HD.append(abs(f[b])/(one*np.finfo(float).eps))
        if r < stop or one < 0.3*NO.row_functional_floor(n):
            break
    return np.array(T), np.array(R), np.array(HD), np.array(L1)


def stage_which_sector(ns=(6, 8, 10, 12), q=2, verbose=True):
    """ Which sector attains `relative_strong`, and by how many nats.

    Both rows are propagated to a COMMON depth grid and compared depth by
    depth -- no early stop on one and padding of the other, which is the shape
    that produced `graphs/complete`'s retracted argmax (registry WC8).
    """
    out = []
    for n in ns:
        Ts, Rs = diag_row(n, q, 'same', 0, 40*n, stop=0.0, parity=0)[:2]
        Tm, Rm = diag_row(n, q, 'mixed', (1 << n) - 2, 40*n, stop=0.0)[:2]
        L = min(len(Ts), len(Tm))
        nats = np.log(Rm[:L]/Rs[:L])
        out.append(dict(n=n, q=q, unit=UNIT, depths=int(L),
                        mixed_wins_everywhere=bool((nats > 0).all()),
                        nats_min=float(nats.min()),
                        nats_max=float(nats.max())))
        if verbose:
            print(f'  n={n:>2}: mixed attains the max at every depth '
                  f'{bool((nats > 0).all())}, by {nats.min():.2f} to '
                  f'{nats.max():.2f} nats over T=1..{L}')
    return out


def stage_which_diagonal(ns=(6, 8, 10), q=2, verbose=True):
    """ The mixed-sector diagonal argmax, with tie counts in TWO named units.

    Every row propagated to a common depth, sampled at `eps` TARGETS rather
    than at fractions of somebody's grid, with this readout's own validity
    depth recorded.
    """
    out = []
    for n in ns:
        N = 1 << n
        oid = orbit_id(n)[:N - 1]
        pi = K.stationary(n, q, 'mixed')
        S = np.zeros((2,)*n + (N - 1,))
        f = S.reshape(N, N - 1)
        f[:, :] = -pi[:, None]
        f[np.arange(N - 1), np.arange(N - 1)] += 1.0
        gs = ensemble.layers(n)
        piv = pi[:N - 1]
        rec = dict(n=n, q=q, sector='mixed', unit=UNIT, samples=[])
        tmax = int(9*n*n)
        allones = 0.0
        for t in range(1, tmax + 1):
            S = K.apply_layer(S, gs, q, 'mixed')
            f = S.reshape(N, N - 1)
            allones = max(allones, float(np.abs(f[N - 1, :]).max()))
            w = f[:N - 1, :]
            w -= w.sum(axis=0)[None, :]*piv[:, None]
            r = np.abs(w[np.arange(N - 1), np.arange(N - 1)]/piv)
            if t == 1 or r.max() < 1.0 or t == tmax:
                v, b, la, oa = _ties(r, oid=oid)
                rec['samples'].append(dict(
                    T=t, eps_r=v, argmax=int(b),
                    zeros=int(n - bin(int(b)).count('1')),
                    ties_labels=la, ties_orbits=oa,
                    pi_argmax_over_pi_max=float(piv[b]/piv.max())))
                if r.max() < 1.0:
                    break
        rec['valid_to_T'] = t
        rec['allones_leak'] = allones
        assert allones < 1e-13, f'leak into the absorbing label at n={n}'
        out.append(rec)
        if verbose:
            for s in rec['samples']:
                print(f'  n={n:>2} T={s["T"]:>4}: eps_r={s["eps_r"]:.5e} '
                      f'argmax={s["argmax"]} ({s["zeros"]} zero(s)) ties '
                      f'{s["ties_labels"]}L/{s["ties_orbits"]}O  '
                      f'pi(argmax)/pi_max={s["pi_argmax_over_pi_max"]:.3e}')
    return out


# --------------------------------------------- the amplitude, and the bound
def stage_amplitude(ns=(6, 8, 10, 12, 14, 16), qs=(2, 3), verbose=True):
    """ `A_mix(n)` from the exact diagonal curve, with the orbit-mass ratio.

    The reported quantity beside `A_mix` is `A_mix |O| pi_b(b)` with `|O| = n`
    (the single-zero orbit) and `pi_b(b) = (q^2-1)/(q^{2n}-1)`.  The Theorist's
    orbit-mass bound says this is `<= r` and `graphs/complete` SATURATES it at
    `r = 1`; his cross-family measurement puts cycle at `0`.  Measured here
    independently, from a different route (a depth curve, not a projector), so
    the two are not one computation twice.

    `spread` is the accuracy of `A_mix`, recorded and not asserted away, and on
    this family it is LARGE -- `7e-2` at `n = 6` rising with `n`, because the
    mixed top is a continuum (`D(1) ~ 1.8/n`) and the argmax label has no
    stabiliser filter, so the rank-1 residual has not decayed anywhere float64
    reaches.  The contamination is positive, so this route OVER-estimates:
    against `stage_amplitude_projector`, which reads the true `c_1(b*)` off an
    eigensolve, the curve is high by `0.03%`, `0.5%`, `2.7%`, `8.2%` at
    `n = 6, 8, 10, 12`.  **Quote the projector value where it exists** and read
    this route as an upper envelope past `n = 12`.
    """
    out = []
    for q in qs:
        for n in ns:
            lam = spectrum.lambda_1(n, q)
            b = (1 << n) - 2
            T, R, HD, L1 = diag_row(n, q, 'mixed', b, 400*n, stop=0.0)
            #: AS DEEP AS FLOAT64 ALLOWS, and the bound is on `||w||_1`, not on
            #: `R`: the headroom is flat in depth (see `diag_row`), so what
            #: expires is the l1 norm against the row-functional floor.  A
            #: fixed `R` window would sit at a different distance from the
            #: floor at every `n`.
            fl = NO.row_functional_floor(n)
            m = np.flatnonzero((R < 1e-2) & (L1 > 1e3*fl))
            if m.size < 5:
                continue
            A = R[m]/lam**T[m]
            pib = (q*q - 1.0)/(q**(2.0*n) - 1.0)
            spread = float((A.max() - A.min())/A.mean())
            rec = dict(n=n, q=q, sector='mixed', unit=UNIT, lambda_1=lam,
                       window_T=[int(T[m[0]]), int(T[m[-1]])],
                       window_R=[float(R[m[-1]]), float(R[m[0]])],
                       A_mix=float(A[-1]), A_mean=float(A.mean()),
                       spread=spread, plateau_converged=bool(spread < 5e-2),
                       headroom_min=float(HD[m].min()),
                       pi_b_b=float(pib), orbit_size=n,
                       orbit_mass_ratio=float(A[-1]*n*pib),
                       bound_r=1,
                       saturates_bound=bool(abs(A[-1]*n*pib - 1.0) < 0.05))
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>2}: A_mix={A[-1]:.5e} (spread '
                      f'{spread:.1e}, headroom {HD[m].min():.1e})   '
                      f'A |O| pi_b(b) = {rec["orbit_mass_ratio"]:.6f}  '
                      f'(bound <= 1; complete saturates, cycle does not)')
    return out


def stage_amplitude_projector(ns=(6, 8, 10, 12), q=2, verbose=True):
    """ The same amplitude from the mixed sector's OWN dense solve.

    Two independent routes to `A_mix` (`PATTERN.md` 0.8: a check has to have
    two inputs).  This one is `c_1(b*) = u_1(b*)^2` with `u_1` from a
    symmetrised solve built FROM THE KERNEL (`sqrt(K_ij K_ji)`), never from
    `pi` -- the mixed reference's dynamic range is `(q^2-1)^n` and the literal
    `sqrt(pi_i/pi_j) K_ij` would destroy exactly the tail entries this reads.

    `sigma(b*) = c_1(b*) pi(b*)` is reported because `PATTERN.md` 0.3 is
    explicit that an `L2`-accurate eigenvector does not give an accurate
    amplitude: the permitted relative error is `2 eta/sqrt(sigma)`.  Here
    `sigma` is `7.2e-2` down to `8.7e-3` over `n = 6..12`, so the amplitude is
    well conditioned -- which is a fact about this label and does not transfer.
    """
    out = []
    for n in ns:
        N = 1 << n
        S = np.zeros((2,)*n + (N,))
        S.reshape(N, N)[np.arange(N), np.arange(N)] = 1.0
        S = K.apply_layer(S, ensemble.layers(n), q, 'mixed')
        M = S.reshape(N, N).T
        pi = K.stationary(n, q, 'mixed')
        live = np.arange(N - 1)
        M = M[np.ix_(live, live)]
        p = pi[live]
        Sy = np.sqrt(np.abs(M*M.T))*np.sign(M)
        w, V = np.linalg.eigh(Sy)
        o = np.argsort(w)[::-1]
        u = V[:, o[1]]/np.sqrt(p)
        u = u/np.sqrt((p*u*u).sum())
        b = N - 2
        c1 = float(u[b]**2)
        pib = (q*q - 1.0)/(q**(2.0*n) - 1.0)
        #: the cluster below `lambda_1` -- `lambda_2` is DOUBLY degenerate
        #: here, so the individual eigenvectors of the pair are basis-dependent
        #: and only the pair's total amplitude is meaningful.
        c23 = float(u.shape[0] and (V[:, o[2]]**2 + V[:, o[3]]**2)[b]/p[b])
        rec = dict(n=n, q=q, sector='mixed', unit=UNIT,
                   lambda_1_solved=float(w[o[1]]),
                   lambda_1_closed=float(spectrum.lambda_1(n, q)),
                   lambda_2_solved=float(w[o[2]]),
                   c1_at_b=c1, c23_at_b=c23,
                   sigma_at_b=float(c1*p[b]),
                   orbit_mass_ratio=float(c1*n*pib))
        out.append(rec)
        if verbose:
            print(f'  n={n:>2}: c_1(b*)={c1:.6e}  c_1 |O| pi_b(b)='
                  f'{rec["orbit_mass_ratio"]:.6f}  sigma(b*)='
                  f'{rec["sigma_at_b"]:.2e}  lambda check '
                  f'{abs(rec["lambda_1_solved"]-rec["lambda_1_closed"]):.1e}')
    return out


# ------------------------------------------------------------- the depth law
def depth_coefficient(q):
    """ `lim_n T(n,q,eps)/n^2` for `relative_strong`.  DERIVED.

    `T = [ln A + ln(1/eps)] / ln(1/lambda_1)`.  The amplitude's leading
    behaviour is fixed by the Haar reference alone: `A ~ rho(n)/pi_b(b)` with
    `pi_b(b) = (q^2-1)/(q^{2n}-1)`, so `ln A = 2n ln q + O(ln n)` whatever
    `rho` is -- the undetermined amplitude constant enters at `O(ln n)` and
    CANNOT change this coefficient.  And `spectrum.lambda_1` gives
    `ln(1/lambda_1) -> 2(1 - 2c)/n = 2(q-1)^2/((q^2+1) n)`.  Hence

        T(n, q, eps)  =  ln(q) (q^2+1)/(q-1)^2 * n^2 * (1 + o(1))

    `3.46574 n^2` at `q = 2`, `1.09861 n^2` at `q = 3`.  Compare
    `graphs/complete`'s `1.155245 n^2` and `graphs/star`'s `(4/3) ln 4`: same
    derivation, three different constants, and none of them transfers.
    """
    return float(np.log(q)*(q*q + 1.0)/(q - 1.0)**2)


def stage_depth_law(ns=(8, 10, 12, 14, 16), qs=(2, 3), eps=(1e-1, 1e-3),
                    verbose=True):
    """ The exact depth-to-reach against the two-term and leading forms.

    Two forms are quoted, and the difference between them is the whole content
    of "the amplitude is not derived":

      two-term  `T = [ln A_mix(n) + ln(1/eps)]/ln(1/lambda_1(n))`  -- uses the
                MEASURED amplitude, so it is `[V]`, and it says how good the
                shape is;
      leading   `T = ln(q)(q^2+1)/(q-1)^2 n^2`                     -- uses no
                amplitude at all, so it is `[D]`, and its residual is the price.
    """
    out = []
    for q in qs:
        cinf = depth_coefficient(q)
        for n in ns:
            lam = spectrum.lambda_1(n, q)
            b = (1 << n) - 2
            T, R, HD, L1 = diag_row(n, q, 'mixed', b, 400*n, stop=0.0)
            fl = NO.row_functional_floor(n)
            m = np.flatnonzero((R < 1e-2) & (L1 > 1e3*fl))
            if m.size < 5:
                continue
            A = float((R[m]/lam**T[m])[-1])
            g = np.log(1.0/lam)
            for e in eps:
                j = int(np.searchsorted(-R, -e))
                if not 0 < j < len(R):
                    continue
                #: log-linear interpolation between the bracketing depths
                t0, t1 = T[j - 1], T[j]
                r0, r1 = R[j - 1], R[j]
                Te = float(t0 + (t1 - t0)*np.log(r0/e)/np.log(r0/r1))
                two = float((np.log(A) + np.log(1.0/e))/g)
                lead = float(cinf*n*n)
                out.append(dict(n=n, q=q, eps=e, unit=UNIT,
                                T_exact=Te, T_two_term=two, T_leading=lead,
                                layers_two_term=two - Te,
                                layers_leading=lead - Te,
                                T_exact_over_n2=Te/(n*n),
                                leading_coefficient=cinf))
                if verbose:
                    print(f'  q={q} n={n:>2} eps={e:.0e}: exact T={Te:8.2f} '
                          f'({Te/(n*n):.4f} n^2)   two-term {two - Te:+7.2f} L'
                          f'   leading {lead - Te:+8.2f} L  '
                          f'(coefficient {cinf:.5f})')
    return out


def stage_reach(q=2, verbose=True):
    """ Where this route stops, and WHICH resource stops it.

    The readout is `|w(b)|/pi_b(b)` with `pi_b(b) = (q^2-1)/(q^{2n}-1)`, so the
    entry being read is `2n ln q` nats below the propagated vector's own norm.
    That is a DYNAMIC-RANGE wall, not the memory wall section D describes --
    half A removed the `2^n x 2^n` array, and what replaces it is the wall
    `graphs/complete` also hit.  The dense `2^n` propagation's own memory wall
    arrives first here because this family has no symmetry reduction per row
    (`README.md`), so the two are reported together rather than one being
    called "the" reach.
    """
    out = []
    for n in (10, 14, 16, 18):
        need = (1 << n)*8*6/2**30                    # ~6 live 2^n arrays
        head_pred = float(np.log(q**(2.0*n))/np.log(10))
        rec = dict(n=n, q=q, gib_estimate=need,
                   nats_below_norm=float(2*n*np.log(q)),
                   decades_below_norm=head_pred,
                   float64_decades=15.95)
        if n <= 16:
            T, R, HD, L1 = diag_row(n, q, 'mixed', (1 << n) - 2, 60, stop=0.0)
            rec['headroom_measured_at_T60'] = float(HD[-1])
        out.append(rec)
        if verbose:
            print(f'  n={n:>2}: the read entry sits {rec["decades_below_norm"]:.1f}'
                  f' decades below the vector norm (float64 has 15.95); '
                  f'{need:.2f} GiB for the dense route'
                  + (f'; measured headroom at T=60 is '
                     f'{rec.get("headroom_measured_at_T60", float("nan")):.1e}'
                     if 'headroom_measured_at_T60' in rec else ''))
    return out


def run(verbose=True):
    cap.hard_cap(120.0)
    #: MEASURED.  The n=16 mixed diagonal curves in `stage_amplitude` and
    #: `stage_depth_law` dominate; the collapse gate and the witness teeth are
    #: under a second between them.
    token = cap.predict('graphs/cycle section D (relative_strong)', 100.0,
                        ns=[10, 16])
    t0 = time.time()
    if verbose:
        print('== half A: the pair max is on the diagonal, both sectors ==')
    coll = stage_collapse(verbose=verbose)
    if verbose:
        print('== half A teeth: the gate must be able to fail ==')
    teeth = stage_collapse_teeth(verbose=verbose)
    if verbose:
        print('== half B: which sector ==')
    sect = stage_which_sector(verbose=verbose)
    if verbose:
        print('== half B: which diagonal, with tie units ==')
    diag = stage_which_diagonal(verbose=verbose)
    if verbose:
        print('== the amplitude, and the orbit-mass bound ==')
    amp = stage_amplitude(verbose=verbose)
    proj = stage_amplitude_projector(verbose=verbose)
    if verbose:
        print('== the depth law ==')
    law = stage_depth_law(verbose=verbose)
    if verbose:
        print('== reach ==')
    reach = stage_reach(verbose=verbose)
    budget = cap.check(token)
    cap.clear_cap()

    #: the two amplitude routes must agree where they overlap
    byn = {(r['n'], r['q']): r for r in amp}
    cross = []
    for r in proj:
        o = byn.get((r['n'], r['q']))
        if o is not None:
            cross.append(dict(n=r['n'], q=r['q'], spread=o['spread'],
                              curve=o['A_mix'], projector=r['c1_at_b'],
                              ratio=float(r['c1_at_b']/o['A_mix'])))
    ok = (all(s['mixed_wins_everywhere'] for s in sect)
          and all(abs(c['ratio'] - 1) < max(5e-3, 2*c['spread'])
                  for c in cross)
          and not any(r['saturates_bound'] for r in amp)
          and all(r['orbit_mass_ratio'] <= 1.0 + 1e-9 for r in amp))
    if verbose:
        for c in cross:
            print(f'  amplitude cross-check n={c["n"]}: curve/projector ratio '
                  f'{c["ratio"]:.6f}  (curve plateau spread '
                  f'{c["spread"]:.1e})')
    return dict(family='graphs/cycle',
                generated_by='families/graphs/cycle/relative_strong.py',
                code_version=1, status='[D] rate + leading depth law, '
                                       '[V] amplitude', interpreter=sys.executable,
                unit=UNIT, eps_unit=UNIT,
                depth_coefficient={str(q): depth_coefficient(q)
                                   for q in (2, 3, 4, 5)},
                cost_seconds=round(time.time() - t0, 3), budget=budget,
                collapse=coll, collapse_teeth=teeth, which_sector=sect,
                which_diagonal=diag, amplitude=amp,
                amplitude_projector=proj, amplitude_cross_check=cross,
                depth_law=law, reach=reach, passed=bool(ok))


if __name__ == '__main__':
    res = run()
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference')
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, 'relative_strong.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\nrelative_strong {"PASSED" if res["passed"] else "FAILED"} in '
          f'{res["cost_seconds"]:.1f}s -> {p}')
    sys.exit(0 if res['passed'] else 1)
