#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The MIXED sector of `graphs/path`, in closed form: the `r = 2` dominant plane,
its canonical basis, and the two strong notions' amplitudes.

THE TRANSPORT, AND WHY IT IS LICENSED WITHOUT A CROSSOVER MEASUREMENT.
`PATTERN.md` 2.5 Test 1: transporting an **exact** closed form through the
sector similarity is an identity, so it needs no conditioning argument -- the
`cond(M) = 2.618^n` ceiling multiplies the INPUT's own relative error, and
`wall_form.py`'s input has none (it is exact at finite `n`, gated at `4.4e-16`).
This file is the second branch of that test not applying, and it is the reason
`wall_form.py` and this file are separate: one holds the exact object, the
other transports it.

WHAT COMES OUT.  With `m^T e_0 = (1,-1)^T`, `m^T e_1 = (q+1, q-1)^T` and
`M = m^{(x)n}`, the transport of a character is

    (M chi_A)(b)  =  2^n q^{n-|A|} * 1{ Z(b) subset A } ,   Z(b) = {i : b_i = 0}

-- so a one-wall character `chi_{A_j}`, `A_j = {0..j}`, survives only at labels
whose zeros all sit in the first `j+1` sites.  Summing `wall_form`'s form gives,
for every `b` except the absorbing all-ones label,

    u^mix_{k,p}(b)  ~  (-1)^{k+1} F(R(b))  +  (-1)^p [ F(L(b)) + w ] ,
    F(t) = sum_{i=1}^{t} sin(k pi i/n) q^i ,

where `L(b)` and `R(b)` are the numbers of LEADING and TRAILING ones of `b`.
**The mixed eigenvector depends on the label through two integers.**  Same `w`
as in `wall_form`, same `lambda_k = 1 - e_k`.  Gated in `stage_transport`:
componentwise eigenvalue-equation residual `<= 2.6e-16`, `q = 2,3,5`,
`n = 4..10`, `k = 1,2`, both `p`.

THE CANONICAL BASIS, AND IT IS A THIRD MECHANISM.  `PATTERN.md` 2.5b's `r > 1`
branch offers two shapes of degenerate plane -- one with a LOCALIZED member
(kill it with a Dirichlet condition; `graphs/complete`) and one with two smooth
profiles (no canonical basis; quote projector-measurable things only).  This
plane is neither.  Its two members are the images of the two same-sign PARITY
blocks, and in the mixed sector that is exactly the split by **reflection
parity**: `p = 0` gives `F(R) + F(L) + w`, symmetric under `L <-> R`; `p = 1`
gives `F(R) - F(L) - w`, antisymmetric.  Reflection is an automorphism of the
path, so the operator commutes with it, so the split is fixed by the operator
and not by the solver -- **canonical, both members simple within their own
symmetry sector, and neither localized**.  Measured `<u_sym, u_anti>_{L2(pi)}
<= 2.5e-16` and the two-member diagonal reproduces the dense rank-2 projector
diagonal to `<= 7.6e-14`, which is the basis-free check `lem:cutbasis` demands.

WHY BOTH MEMBERS ARE KEPT SEPARATELY.  The `relative_strong` readout is
quadratic and wants only `diag P_2 = u_sym^2 + u_anti^2`; the `additive_strong`
readout is an `l1` norm of `u_sym(b) u_sym + u_anti(b) u_anti` and needs the
members individually, because the near-cancellation between them IS the
content.  That is the same asymmetry `PATTERN.md` C records against D, and it
is why this file exposes `members()` and not only `projector_diag()`.

EVERY FUNCTIONAL IS `O(n^2)`.  Labels fall into classes indexed by `(l, r)`,
`l + r <= n-1`; the class mass under `pi(b) ~ (q^2-1)^{#zeros(b)}` is
`(q^2-1)^2 q^{2(n-l-r-2)}` for `l + r <= n-2` and `q^2-1` for `l + r = n-1`
(the single-zero labels), over `q^{2n} - 1`.  So norms, `l1` functionals and
argmaxes are sums over `~n^2/2` classes and no `2^n` array is formed.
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
from families.graphs.path import eigenvector as EV                 # noqa: E402
from families.graphs.path import spectrum as SP                    # noqa: E402
from families.graphs.path import wall_form as WF                   # noqa: E402

#: The tie unit for every count in this file, named in the field (rule 22).
#: Classes here are `(leading ones, trailing ones)` pairs and are NOT labels:
#: the extremal class `(0, n-1)` holds exactly one label and its reflection
#: `(n-1, 0)` another, while a bulk class holds `2^{n-l-r-2}` labels.  Quoting
#: a class count as a label count is exactly the error `PATTERN.md` C 2.1 has
#: on record.
TIE_UNIT = ('labels (the mixed sector is not split by parity, so this is the '
            'count over all 2^n - 1 non-absorbing labels; the (l,r) CLASS '
            'count of the same argmax is 2 as well here, because the extremal '
            'classes are singletons -- they do not coincide in the bulk)')


# ------------------------------------------------------------ the class grid
def classes(n):
    """ `(l, r)` for every class, as two integer arrays. `l + r <= n-1`. """
    l, r = np.meshgrid(np.arange(n), np.arange(n), indexing='ij')
    keep = (l + r) <= n - 1
    return l[keep], r[keep]


def class_mass(n, q, l, r):
    """ `pi` mass of the class `(l, r)`, normalised over the non-absorbing
    labels.  `x = q^2 - 1` per zero; the class fixes two zeros (one, when
    `l + r = n - 1`) and leaves `n - l - r - 2` free sites. """
    x = q*q - 1.0
    # Written with the `q^{2n}` DIVIDED OUT rather than formed and cancelled:
    # `q**(2.0*n)` overflows a float64 at `q=5, n>=110` (and `OverflowError`s
    # on a Python int), which would make the mixed route -- and with it
    # `deliverables.amplitudes` -- unreachable at exactly the `(n, q)` the
    # asymptotics need.  Algebraically identical, term by term:
    #   bulk       x^2 q^{2(n-l-r-2)} / (q^{2n}-1) = x^2 q^{-2(l+r+2)}/(1-q^{-2n})
    #   l+r = n-1  x            / (q^{2n}-1) = x q^{-2n}      /(1-q^{-2n})
    z = float(q)**(-2.0*n)
    m = np.where(l + r == n - 1,
                 x*z,
                 x*x*np.float_power(float(q), -2.0*(l + r + 2)))
    return m/(1.0 - z)


def class_size(n, l, r):
    """ How many labels are in the class -- kept separate from the mass so a
    tie count can be quoted in either unit and say which. """
    return np.where(l + r == n - 1, 1, 2.0**np.maximum(n - l - r - 2, 0))


# ------------------------------------------------------------- the two members
def _F(n, q, k):
    """ `F[t] = sum_{i=1}^{t} sin(k pi i/n) q^i`, `t = 0..n-1`. """
    t = np.arange(n)
    return np.concatenate([[0.0], np.cumsum(np.sin(k*np.pi*t[1:]/n)
                                            * float(q)**t[1:])])


def raw_class(n, q, k, p, l, r):
    """ The unnormalised mixed eigenvector on the class grid. """
    _, w = WF.coeffs(n, q, k, p)
    F = _F(n, q, k)
    return ((-1.0)**(k + 1))*F[r] + ((-1.0)**p)*(F[l] + w)


def members(n, q, k=1):
    """ `(l, r, mass, u_sym, u_anti)` -- the two canonical members of the
    level-`k` mixed plane on the class grid, each normalised to
    `sum_classes mass * u^2 = 1`, which is `E_pi[u^2] = 1`.

    `u_sym` is the image of the even same-sign parity block and is symmetric
    under `l <-> r`; `u_anti` is the image of the odd block and antisymmetric.
    """
    l, r = classes(n)
    mass = class_mass(n, q, l, r)
    out = []
    for p in (0, 1):
        v = raw_class(n, q, k, p, l, r)
        out.append(v/np.sqrt(float(mass @ (v*v))))
    return l, r, mass, out[0], out[1]


def projector_diag(n, q, k=1):
    """ `diag P_2 (b) = u_sym(b)^2 + u_anti(b)^2` on the class grid -- the
    `relative_strong` rank-2 amplitude, formed as a projector diagonal and
    never as two amplitudes and a difference (`PATTERN.md` 0.3). """
    l, r, mass, us, ua = members(n, q, k)
    return l, r, mass, us*us + ua*ua


def amp_relative_strong(n, q, k=1):
    """ `(max_b diag P_2, argmax label, ties in labels, ties in classes)`.

    The argmax is the single-zero label at an END of the chain -- `0 1...1` and
    its reflection `1...1 0`, class `(0, n-1)` and `(n-1, 0)`.  Both the label
    and the class count are returned because they are different integers in
    general (see `TIE_UNIT`).
    """
    l, r, mass, d = projector_diag(n, q, k)
    mx = float(d.max())
    hit = d >= mx*(1 - 1e-12)
    labels = float(class_size(n, l[hit], r[hit]).sum())
    return mx, int(hit.sum()), labels, [(int(a), int(b))
                                        for a, b in zip(l[hit], r[hit])]


def amp_additive_strong(n, q, k=1, max_classes=4000):
    """ `max_b || ( u_sym(b) u_sym + u_anti(b) u_anti )^+ ||_{L1(pi)}` --
    `PATTERN.md` C's rank-`r` additive amplitude at `r = 2`.

    The factor `2` of `eps_a = 2 max_b TVD` cancels here exactly as it does at
    `r = 1`: `<pi, u_i> = 0` for both members, so the combination has zero mean
    and its positive part carries half its `l1` norm.  So
    `eps_a_hat(T) = lambda_1^T * max_b E_pi| u_sym(b) u_sym + u_anti(b) u_anti |`.

    **The members enter separately and the cancellation between them is the
    content**, which is why a projector-only route closes `relative_strong` on
    this family and does not close this one.
    """
    l, r, mass, us, ua = members(n, q, k)
    if l.size > max_classes:
        raise AssertionError(
            f'{l.size} classes at n={n}: the O(classes^2) l1 sweep would '
            f'allocate {l.size**2*8/1e6:.0f} MB. Raise max_classes knowingly '
            f'or restrict n -- do not silently subsample the label range.')
    g = np.outer(us, us) + np.outer(ua, ua)           # rows: b, cols: a
    val = np.abs(g) @ mass
    i = int(np.argmax(val))
    hit = val >= val[i]*(1 - 1e-12)
    return dict(value=float(val[i]),
                argmax_classes=[(int(a), int(b))
                                for a, b in zip(l[hit], r[hit])],
                ties_classes=int(hit.sum()),
                ties_labels=float(class_size(n, l[hit], r[hit]).sum()),
                tie_unit=TIE_UNIT,
                # <pi, g_b> = 0 is what makes the positive part half the l1 and
                # the factor 2 cancel; asserted, not assumed.
                mean_residual=float(np.abs(g @ mass).max()))


# ------------------------------------------------------- dense gate helpers
def label_lr(n):
    """ `(L, R)` for all `2^n` labels.  Gate-only; `2^n`. """
    K._refuse_if_too_large('label_lr', n, itemsize=16)
    N = 1 << n
    bits = ((np.arange(N)[:, None] >> np.arange(n - 1, -1, -1)[None, :]) & 1)
    run = np.zeros(N, dtype=np.int64)
    L = np.zeros(N, dtype=np.int64)
    alive = np.ones(N, dtype=bool)
    for i in range(n):
        alive &= bits[:, i] == 1
        L += alive
    alive = np.ones(N, dtype=bool)
    for i in range(n - 1, -1, -1):
        alive &= bits[:, i] == 1
        run += alive
    return L, run


def u_dense(n, q, k, p):
    """ The transported eigenvector at every non-absorbing label, normalised in
    `L2(pi_mixed)`, with the label list. """
    idx = SP.mixed_index(n)
    pi = K.stationary(n, q, 'mixed')[idx]
    pi = pi/pi.sum()
    L, R = label_lr(n)
    v = raw_class(n, q, k, p, L[idx], R[idx])
    return idx, v/np.sqrt(pi @ (v*v)), pi


# ----------------------------------------------------------------- the stages
NS_GATE = (4, 5, 6, 7, 8, 9, 10)
QS = (2, 3, 5)


def stage_transport(ns=NS_GATE, qs=QS, verbose=True):
    """ The transported form against the mixed kernel, three ways.

    (a) the componentwise eigenvalue equation for each member -- basis-free and
        therefore the only per-member check that is well posed in a sector
        where every level is two-fold (`lem:cutbasis`);
    (b) `<u_sym, u_anti>_{L2(pi)}`, which says the split is the orthogonal one
        and not merely a spanning pair;
    (c) `u_sym^2 + u_anti^2` against `eigenvector.mixed_projector`'s diagonal,
        which is the `P_r`-measurable comparison and is the one that would
        catch a wrong pair spanning the right plane.
    """
    out = []
    for q in qs:
        for n in ns:
            idx = SP.mixed_index(n)
            Kd = SP.dense_kernel(n, q, 'mixed')[np.ix_(idx, idx)]
            worst = 0.0
            for k in (1, 2):
                for p in (0, 1):
                    _, u, pi = u_dense(n, q, k, p)
                    r = np.abs(Kd @ u - WF.lam(n, q, k)*u).max()
                    worst = max(worst, float(r/np.abs(u).max()))
            _, us, pi = u_dense(n, q, 1, 0)
            _, ua, _ = u_dense(n, q, 1, 1)
            ov = float(abs(pi @ (us*ua)))
            _, r_used, wv, P, pi2, diag = EV.mixed_projector(n, q, r=2)
            dg = us*us + ua*ua
            rel = float(np.abs(dg - diag).max()/diag.max())
            out.append(dict(n=n, q=q, r_used=int(r_used),
                            max_eigen_equation_residual=worst,
                            sym_anti_overlap=ov, projector_diag_rel_dev=rel))
            if verbose:
                print(f'  n={n:2d} q={q}  eig-eq {worst:.2e}  '
                      f'<sym,anti> {ov:.2e}  diag P_2 vs dense {rel:.2e}')
    return out


def stage_argmax(ns=NS_GATE, qs=(2, 3), verbose=True):
    """ 2.1/2.2 for the mixed sector: the `relative_strong` amplitude argmax,
    derived on the class grid and gated against a sweep of the dense projector
    diagonal, with BOTH tie counts and the unit named. """
    out = []
    for q in qs:
        for n in ns:
            mx, ties_cls, ties_lab, cls = amp_relative_strong(n, q)
            _, r_used, wv, P, pi, diag = EV.mixed_projector(n, q, r=2)
            idx = SP.mixed_index(n)
            hit = np.where(diag >= diag.max()*(1 - 1e-9))[0]
            out.append(dict(
                n=n, q=q, derived_max=mx, derived_classes=cls,
                derived_ties_classes=ties_cls, derived_ties_labels=ties_lab,
                tie_unit=TIE_UNIT,
                swept_max=float(diag.max()),
                swept_labels=[format(int(idx[i]), f'0{n}b') for i in hit],
                swept_ties_labels=int(hit.size),
                rel_err=float(abs(mx - diag.max())/diag.max())))
            if verbose:
                print(f'  n={n:2d} q={q}  derived {mx:.6e} at classes {cls} '
                      f'({ties_lab:.0f} labels)  swept '
                      f'{out[-1]["swept_labels"]}  rel err '
                      f'{out[-1]["rel_err"]:.1e}')
    return out


def stage_amplitudes(ns=(4, 6, 8, 10, 12, 16, 24, 32, 48, 64), qs=(2, 3),
                     verbose=True):
    """ The two strong amplitudes past the dense wall, with the same-sign ones
    beside them so the sector max is decided in the record rather than in
    prose. """
    out = []
    for q in qs:
        for n in ns:
            mx, tc, tl, cls = amp_relative_strong(n, q)
            ad = amp_additive_strong(n, q)
            same_rel = WF.amp_relative(n, q, 1, 0)
            same_add, _ = WF.amp_additive(n, q, 1, 0)
            out.append(dict(
                n=n, q=q, lam_1=WF.lam(n, q, 1),
                A_relative_mixed=mx, A_relative_same=same_rel,
                A_additive_mixed=ad['value'], A_additive_same=same_add,
                additive_argmax=ad, additive_mean_residual=ad['mean_residual'],
                relative_argmax_classes=cls, ties_labels=tl,
                strong_sector=('mixed' if mx > same_rel else 'same')))
            if verbose:
                print(f'  n={n:3d} q={q}  A_rel mixed {mx:.4e} vs same '
                      f'{same_rel:.4f}   A_add mixed {ad["value"]:.4e} vs same '
                      f'{same_add:.4f}   add argmax {ad["argmax_classes"]} '
                      f'x{ad["ties_labels"]:.0f} labels')
    return out


def stage_exact(ns=(4, 6, 8), qs=(2, 3), n_depths=6, verbose=True):
    """ 2.3/2.5's "check against exact", in the mixed sector, for BOTH strong
    notions at once -- and the collapse measurement beside them.

    The estimates being checked are
        relative:  eps_r^mix(T) ~ (max_b diag P_2) lambda_1^T
        additive:  eps_a^mix(T) ~ (max_b E_pi|g_b|) lambda_1^T     [the 2 of
                   `eps_a = 2 max_b TVD` already cancelled by <pi, g_b> = 0]
    and what is reported is the RATIO exact/estimate at each depth, which must
    approach `1` from below for the relative one (it is a truncation of a
    non-negative sum, `PATTERN.md` 0.4) and need not for the additive one (the
    `l1` truncation is not a bound, `PATTERN.md` C 2.3).

    THE COLLAPSE IS RECORDED, NOT MEASURED FOR EVIDENCE.  This family's layer
    is a mixture over gate sets of single Haar gates on disjoint supports,
    i.i.d. across depth, so `cor:gramgaterule` gives `A1''` at EVERY depth and
    the mixed pair max EQUALS the mixed diagonal max -- `PATTERN.md` D says to
    cite the corollary and skip the measurement.  The ratio is recorded anyway
    because it is free, and it is labelled as an observation: `PATTERN.md` D's
    third rider is explicit that a collapse observation is not a confirmation.
    """
    from shared import notions as NT
    out = []
    for q in qs:
        for n in ns:
            Kd = SP.dense_kernel(n, q, 'mixed')
            H = K.haar_kernel(n, q, 'mixed')
            pi = K.stationary(n, q, 'mixed')
            A_rel = amp_relative_strong(n, q)[0]
            A_add = amp_additive_strong(n, q)['value']
            lam1 = WF.lam(n, q, 1)
            # DEPTHS FROM THE FLOOR, NOT FROM A ROUND NUMBER.  The estimate
            # decays like lambda_1^T and the row functionals bottom out at
            # `row_functional_floor`; a fixed depth grid runs the small `n`
            # deep into roundoff, where the ratio below reads 1e5 or 0 and
            # says nothing.  `T_stop` is where the estimate reaches 1e3 times
            # the floor.
            floor = NT.row_functional_floor(n)
            T_stop = int(np.log(1e3*floor/A_add)/np.log(lam1))
            depths = [max(1, int(round(T_stop*j/n_depths)))
                      for j in range(1, n_depths + 1)]
            # ONE LAYER PER MULTIPLY, NOT `matrix_power` OF A LARGE STEP.
            # An earlier version advanced by `matrix_power(K, 71)` and the
            # ratios below drifted to 1.04-1.21 and then sat FLAT there, which
            # reads exactly like a converged wrong amplitude.  It is
            # accumulation: squaring a row-stochastic K with absolute error E
            # gives KE + EK, so the error grows with the depth of the SQUARING
            # tree, and the deviation being measured is 1e-8 of the row.
            # Single-step iteration at the same final depths returns
            # `1.000000` (n=6, q=2, T=240..320).  Recorded rather than tuned
            # away: the wrong version was the plausible one.
            P = np.linalg.matrix_power(Kd, 1)
            reached = 1
            for T in depths:
                while reached < T:
                    P = P @ Kd
                    reached += 1
                pair, col, at, ties = NT.pair_functional(P, H, 'closed_form')
                tvd, pair2, diag = NT.row_functionals(P, H, 'closed_form')
                dia = np.abs(np.diag(P)/np.where(pi > 0, pi, 1.0) - 1.0)
                dia = np.where(pi > 0, dia, 0.0)
                eps_r = float(pair.max())
                eps_a = 2.0*float(tvd.max())
                row = dict(n=n, q=q, T=T,
                           eps_r_exact=eps_r, eps_a_exact=eps_a,
                           eps_r_estimate=A_rel*lam1**T,
                           eps_a_estimate=A_add*lam1**T,
                           ratio_relative=eps_r/(A_rel*lam1**T),
                           ratio_additive=eps_a/(A_add*lam1**T),
                           pair_over_diagonal=eps_r/float(dia.max()),
                           # column ties AT the argmax row -- NOT the label tie
                           # count, which is 2 by reflection.  Two different
                           # integers, named (PATTERN.md C 2.1).
                           argmax_row=format(int(np.argmax(pair)), f'0{n}b'),
                           argmax_column_ties=int(ties[int(np.argmax(pair))]),
                           above_floor=bool(float(tvd.max()) > 1e3*floor))
                out.append(row)
                if verbose:
                    print(f'  n={n} q={q} T={T:4d}  rel exact/est '
                          f'{row["ratio_relative"]:.6f}  add exact/est '
                          f'{row["ratio_additive"]:.6f}  pair/diag '
                          f'{row["pair_over_diagonal"]:.6f}  '
                          f'{"" if row["above_floor"] else "BELOW FLOOR"}')
    return out


def stage_teeth(verbose=True):
    """ Corrupt the transport; record the margins.

    `L <-> R swapped in one term only` breaks the reflection symmetry that
    makes the split canonical; `F(t) without the q^i weight` is the transport
    with the similarity's `q` dropped, which is the one error that leaves a
    plausible-looking vector; `w dropped` is `wall_form`'s tooth carried
    through the transport, to show it survives it.
    """
    n, q = 8, 2
    idx = SP.mixed_index(n)
    Kd = SP.dense_kernel(n, q, 'mixed')[np.ix_(idx, idx)]
    pi = K.stationary(n, q, 'mixed')[idx]
    pi = pi/pi.sum()
    L, R = label_lr(n)
    L, R = L[idx], R[idx]
    lam1 = WF.lam(n, q, 1)
    cj, w = WF.coeffs(n, q, 1, 0)

    def resid(v):
        v = v/np.sqrt(pi @ (v*v))
        return float(np.abs(Kd @ v - lam1*v).max()/np.abs(v).max())

    F = _F(n, q, 1)
    Fnq = np.concatenate([[0.0], np.cumsum(np.sin(np.pi*np.arange(1, n)/n))])
    out = {
        'true_transport': resid(F[R] + F[L] + w),
        'reflection_broken': resid(F[R] + F[L + 0]*0.5 + w),
        'q_weight_dropped': resid(Fnq[R] + Fnq[L] + w),
        'w_dropped': resid(F[R] + F[L]),
        # The absorbing all-ones label is a closed class, so any eigenvector
        # at lambda != 1 must vanish there.  The (l,r) form above drops the
        # `w q^n` term that only that label sees, so the identity is checked
        # here on the FULL transported character sum instead -- and it is an
        # identity, not an imposed boundary condition.
        'absorbing_label_relative_value': float(abs(
            (cj*(q**(n - 1.0 - np.arange(n - 1)) + q**(np.arange(n - 1) + 1.0))
             ).sum() + w*(q**(1.0*n) + 1.0))
            / (abs(w)*q**(1.0*n))),
    }
    if verbose:
        for k, v in out.items():
            print(f'  {k}: {v}')
    return out


def run(verbose=True):
    t0 = time.time()
    rec = dict(family='graphs/path',
               generated_by='families/graphs/path/mixed_form.py',
               code_version=1,
               notion='relative_strong / additive_strong amplitude (mixed)',
               sector='mixed', interpreter=sys.executable, status='[D]',
               tolerance=1e-12, tie_unit=TIE_UNIT,
               unit='A_additive is max_b E_pi|g_b|; eps_a = lambda_1^T * A, '
                    'the 2 of eps_a = 2 max_b TVD already cancelled',
               route='exact symbolic transport of the wall form through '
                     'M = m^(x)n; (l,r) class grid; gated against dense_2n')
    if verbose:
        print('the transport, gated three ways:')
    rec['transport'] = stage_transport(verbose=verbose)
    if verbose:
        print('the mixed amplitude argmax:')
    rec['argmax'] = stage_argmax(verbose=verbose)
    if verbose:
        print('amplitudes past the dense wall:')
    rec['amplitudes'] = stage_amplitudes(verbose=verbose)
    if verbose:
        print('against exact (2.3/2.5), and the collapse observation:')
    rec['exact'] = stage_exact(verbose=verbose)
    if verbose:
        print('teeth:')
    rec['teeth'] = stage_teeth(verbose=verbose)
    rec['cost_seconds'] = round(time.time() - t0, 3)
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, 'results', 'mixed_form.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(rec, fh, indent=1, sort_keys=True)
    if verbose:
        print(f'wrote {path}  ({rec["cost_seconds"]} s)')
    return rec


if __name__ == '__main__':
    run()
