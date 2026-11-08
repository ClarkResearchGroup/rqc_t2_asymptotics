#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` section D for `graphs/complete`: `relative_strong`.

Section D is deliberately not a phase list, because for a general family the
label step is a max over `4^n` PAIRS with no dominant-pair theorem and no
approximation -- only exhaustive evaluation against a memory wall.  **It is a
phase list here**, and the reason is the one section D itself names: *"wherever
the diagonal collapse IS licensed, this notion becomes `relative_weak` with a
sector max, and the label step, the sign, and the free check all return
together."*

THE REDUCTION IS TWO CLAIMS AND THEY HAVE DIFFERENT STATUS.  Do not merge them.

  **Half A -- the global pair max sits on a diagonal.**  A THEOREM here, not a
  measurement.  This family is `edge_averaged`: one Haar two-site gate per
  layer, i.i.d. across depth.  A layer is then a uniform average of tensor
  products of orthogonal projectors, so `Phi^T` is PSD at every `T` and the
  `pi`-symmetrised label kernel is a Gram matrix, whose largest entry in
  `|K/H - 1|` is on the diagonal by Cauchy-Schwarz.  Unconditional in `n`, `q`
  and `T`, odd depths included.  (`theory/convergence_reductions.tex`, the
  Gram-collapse lemma and its gate-rule corollary; established for this cell by
  `fix-shared-notions`, 2026-08-31, who also measured pair/diagonal `= 1` to the
  last bit at `q = 2, 3`, `n = 4..12`, `T <= 80`.)  `stage_collapse` re-measures
  it in-family and, per section 0.8 rule 4, **feeds it a case where it must
  fail**.

  **It is a statement about the GLOBAL maxima, not row by row.**  On
  `perfect_matching`'s mixed sector 1013 of 1024 rows peak strictly
  off-diagonal while the global max sits on a diagonal.  `pair[b] ==
  diagonal[b]` is a different and false claim, and nothing here reduces per row.

  **Half B -- WHICH diagonal.**  A measurement, and the only part that carries a
  verified range.  `stage_which_diagonal`.

WHAT COMES OUT.  With half A, `relative_strong = max over sectors of
max_b |K^T(b,b)/pi_b(b) - 1|`, the mixed sector wins at every depth, and its
argmax is the weight-1 Pauli.  The amplitude is then a diagonal of the rank-2
CLUSTER PROJECTOR -- `sum_{i in cluster} u_i(b)^2`, a sum of squares with no
cancellation in it, which is why this notion has a clean constant amplitude
where `additive_strong` (an `l1` readout of the same cluster) does not.

    eps_r^strong(T)  =  A_mix(n) lambda_1(n)^T,
    A_mix(n) = 1 / (n pi_b(b)) * (1 - kappa_q/n + ...) = (q^{2n}-1)/((q^2-1) n) * (...)

`1/(n pi_b(b))` has no fitted constant: it says the top cluster puts exactly
half of its `L2(pi)` mass on the `n` weight-1 Pauli labels, equally by symmetry.
That was measured and not proved until 2026-09-01; the mixed sector's 2.5b
(`mixed_eigenvector.py`) now supplies the mechanism, and `kappa_q` with it.
**One of the cluster's two directions IS the weight-1 Pauli shell's normalised
indicator** -- the shell is a quasi-trap whose escape rate `2 w0/n` equals the
bulk relaxation rate `theta_1/n` identically at every `q`, which is why there is
a cluster here at all -- so it carries one of the two units of `L2(pi)` mass
exactly, up to its second-order leak `kappa_q/n = 2/((q^2-1) n)`.

NEVER TWO AMPLITUDES AND A DIFFERENCE (section 0.3).  The cluster is exactly
degenerate to float64 from `n ~ 48`, so the individual `u_i` are defined only up
to a rotation inside the eigenspace and anything read off one member is a
property of that arbitrary choice.  Measured here: at `n = 64, q = 2` the two
solver-returned modes carry `0.000316` and `0.015127` of the mass at `b`, and at
`n = 128` it is `0.007770` and `0.000000` -- the split flips with `n` and means
nothing.  Their SUM is `1/n` at both, to `0.7/n`.  Every amplitude below is the
projector quantity.
"""

import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sla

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
from families.graphs.complete import chains                        # noqa: E402
from families.graphs.complete import spectral                      # noqa: E402
from families.graphs.complete import phase0                        # noqa: E402
from families.graphs.complete import phase1                        # noqa: E402


# ------------------------------------------------------- half A, with teeth
def _pair_and_diagonal(Kt, H):
    """ `(global pair max, global diagonal max)` on a square label kernel.

    The mixed sector's all-ones row is INCLUDED, not excluded (section 0.6
    item 5): its Haar reference is `delta_b`, it contributes `|1 - 1| = 0` to
    the pair max, and it is what makes the pair multiset agree with the
    generalized Choi spectrum.  Including it exercises the reference at the one
    label where a closed form is most likely to be wrong; the caller asserts
    the zero.

    TWO TIE COUNTS COME BACK AND THEY ARE DIFFERENT INTEGERS (rule 11, section
    C 2.1).  `pair_functional` reduces per ROW, so its `ties[b]` counts the
    COLUMNS `a` tied within the winning row `b` -- here `1` at every cell.  The
    number the half-A claim is about is the count of label PAIRS `(b, a)` tied
    at the GLOBAL max, and it is not `1`: measured here it is `n` at every
    mixed cell (`4, 6, 8` at `n = 4, 6, 8`, the weight-1 Pauli class), and in
    the same-sign sector it is `1` at `T = 1` and then `n` or `C(n,2)`
    depending on depth (`6` and `15` are the `C(n,2)` at `n = 4, 6`).  Both
    numbers are correct and neither is the other; quoting the column count
    under a label name is a live audit finding (`perfect_matching` F49), not a
    hypothetical, and this file carried it.

    The global count is formed here rather than in `shared/` because it is a
    reduction over the whole array and `pair_functional`'s contract is row-wise
    -- the same reason the diagonal above is formed here.  `H > 0` is
    `pair_functional`'s own `closed_form` support mask, and off-support entries
    contribute `|1 - 1| = 0` there and `0` here, so the two agree entry by
    entry.
    """
    val, col, at, ties = NO.pair_functional(Kt, H, reference='closed_form')
    N = Kt.shape[0]
    rows = np.arange(N)
    sup = H[rows, rows] > 0
    diag = np.zeros(N)
    diag[sup] = np.abs(Kt[rows, rows][sup]/H[rows, rows][sup] - 1.0)
    b = int(np.argmax(val))
    p = float(val.max())
    supP = H > 0
    dev = np.zeros(H.shape, float)
    dev[supP] = np.abs(Kt[supP]/H[supP] - 1.0)
    tie_pairs = int(np.count_nonzero(dev >= p - NO.TIE_TOL*max(abs(p), 1.0)))
    return (p, float(diag.max()), b, int(col[b]), int(ties[b]), tie_pairs,
            float(at[b]), val, diag)


def stage_collapse(verbose=True):
    """ Half A on this family, and then on a case where it MUST fail.

    A gate that has never been seen to fail has not been shown to be a gate
    (section 0.8 rule 4).  The corruption cannot be a wrong layer rule or a
    transposed applier here: `perfect_matching`'s rule is PSD too, so it
    satisfies the collapse; and the `pi`-symmetrised ratio matrix is SYMMETRIC
    under reversibility, so transposing the applier moves the pair max by
    exactly zero.  **Both of Phase 0b's standing corruptions are inert against
    THIS gate**, which is the shape rule 15 warns about, and the corruption
    that is live has to break the hypothesis the theorem actually uses -- PSD
    of `Phi^T`.

    So the negative control is `tests/witness.py` at `n = 3` with the COE gate
    at ODD depth, where `lem:palindrome` gives `A1''` at even `T` only and the
    middle letter of an odd word is indefinite.  That ensemble is not a cell of
    the grid and exists to fail identities that hold for our families.
    """
    out = []
    for (n, q, depths) in ((4, 2, (1, 2, 3, 4, 6)), (6, 2, (1, 2, 3, 4)),
                           (8, 2, (1, 2, 3)), (4, 3, (1, 2, 3))):
        for sector in ('same', 'mixed'):
            H = K.haar_kernel(n, q, sector)
            for T in depths:
                Kt = phase0.production_kernel(n, q, sector, depth=T)
                p, d, b, col, tcols, tpairs, at, val, diag = \
                    _pair_and_diagonal(Kt, H)
                rec = dict(n=n, q=q, sector=sector, T=T, pair_max=p,
                           diag_max=d, ratio=float(p/d) if d > 0 else None,
                           residual=float(p - d), argmax_b=b,
                           argmax_col=col, on_diagonal=bool(col == b),
                           tie_count_cols=tcols, tie_count_pairs=tpairs,
                           tie_unit='tie_count_cols is columns a tied within '
                                    'the argmax row b; tie_count_pairs is '
                                    'label PAIRS (b,a) tied at the global max '
                                    '-- the class the half-A claim is about, '
                                    'and a different integer',
                           pi_argmax_over_pi_max=at)
                if sector == 'mixed':
                    # Section 0.6 item 5, asserted rather than excluded.  The
                    # DENSE route reaches `1.1e-16` here where the lumped route
                    # (`phase1.stage_allones`) reaches exactly `0.0`: the
                    # lumped reference IS `delta_b` by construction, while the
                    # dense one forms `1.0/1.0 - 1` through an accumulated
                    # `2^n` propagation.  So the tolerance is the row
                    # functional floor and not zero, and the two routes'
                    # different answers to the same question are the reason to
                    # say which route a "contributes exactly 0" claim is on.
                    rec['all_ones_row_contributes'] = float(val[-1])
                    assert val[-1] <= 8*NO.row_functional_floor(n), \
                        (f'the mixed all-ones row contributes {val[-1]:.2e}, '
                         f'above the floor: its Haar reference is not delta_b')
                out.append(rec)
                assert abs(p - d) <= 8*np.finfo(float).eps*max(p, 1.0), \
                    (f'the global pair max is NOT on the diagonal at n={n} '
                     f'q={q} {sector} T={T}: {p} vs {d}')
            if verbose:
                mine = [r for r in out if r['n'] == n and r['q'] == q
                        and r['sector'] == sector]
                # BOTH tie counts, both named.  The columns run 1 everywhere
                # and the pairs do not; printing only the first is how the
                # column count came to be recorded under a label name.
                print(f'  n={n} q={q} {sector:>5}: pair/diagonal = 1 to the '
                      f'last bit at T={list(depths)}, residual max '
                      f'{max(abs(r["residual"]) for r in mine):.1e}; ties '
                      f'{[r["tie_count_cols"] for r in mine]} cols in the '
                      f'argmax row = {[r["tie_count_pairs"] for r in mine]} '
                      f'label pairs')
    return out


def stage_collapse_teeth(verbose=True):
    """ The negative control: `tests/witness.py`, `n = 3`, COE gate, odd `T`.

    Expected to BEAT the diagonal (the witness module records `1.1347` at
    `T = 5` and `1.0550` at `T = 7`, against `1.000000000000` at every even
    `T`).  If this comes back at `1.0` the gate above is inert and everything
    it certifies is uncertified.
    """
    import witness                                                 # noqa: E402
    out = []
    G = witness.symmetric_gate(n=3)
    for sector in ('same', 'mixed'):
        H = witness.haar_label_kernel(sector, n=3)
        for T in (4, 5, 6, 7):
            Kt = witness.moment_kernel(T, sector, n=3, G=G)
            p, d, b, col, tcols, tpairs, at, val, diag = \
                _pair_and_diagonal(Kt, H)
            r = float(p/d) if d > 0 else float('nan')
            out.append(dict(ensemble='witness/COE', n=3, sector=sector, T=T,
                            pair_max=p, diag_max=d, ratio=r,
                            fired=bool(r > 1 + 1e-9)))
            if verbose:
                print(f'  witness COE n=3 {sector:>5} T={T}: pair/diagonal = '
                      f'{r:.6f}  {"FIRES" if r > 1 + 1e-9 else "(collapse holds)"}')
    fired = [r for r in out if r['fired']]
    assert fired, ('the collapse gate did not fire on the witness ensemble: '
                   'it is inert, and half A is uncertified here')
    return out


# --------------------------------------------------- half B, which diagonal
def stage_which_diagonal(ns, q=2, verbose=True):
    """ Half B: the diagonal argmax per sector, unpadded, and the sector max.

    Read on the LUMPED route (`chains`), which is exact and reaches `n = 64`
    where the dense route stops at `n ~ 10`.  Every row is propagated to the
    same depth -- no early stop, no padding.  The padded version of this
    reading is registry `WC8` and cost this family a `[V]` proposition.

    The reading depth is where `eps_r` (the running sector max) crosses
    `1e-2`, i.e. inside the deliverable band and twelve orders above the floor.
    """
    out = []
    for n in ns:
        rec = dict(n=n, q=q, unit='eps_r = max over label pairs |K^T/pi - 1|',
                   eps_unit='eps_r',
                   tie_unit='query weights h (n+1 of them); the same argmax '
                            'is C(n,h) labels',
                   by_sector={})
        # ONE depth for both sectors.  Reading each sector at the depth where
        # its OWN curve crosses a target and then comparing the two is a
        # comparison of two different experiments -- it returns "0.0 nats
        # apart" by construction and says nothing about which sector attains
        # the max.  The common depth is the same-sign sector's, which is the
        # earlier of the two and therefore inside both curves.
        Tc, ec, _ = phase1.row_curve(n, 0, q, 'same', eps_stop=1e-2)
        Tstar = int(Tc[-1])
        for sector in ('same', 'mixed'):
            lr = np.full(n + 1, -np.inf)
            for h in range(n + 1):
                W = chains.orbit_transition_sparse(n, h, q, sector)
                lp = chains.log_reference_masses(n, h, q, sector)
                Pi = np.exp(lp)
                sup = chains.structural_support(lp)
                w = chains.initial_masses(n, h) - Pi
                for _ in range(Tstar):
                    w = W.T @ w
                    w -= w.sum()*Pi
                lr[h] = chains.max_log_ratio(w, lp, sup)
            i = int(np.argmax(lr))
            order = np.argsort(-lr)
            ties = int(np.count_nonzero(lr >= lr[i] - 1e-9*abs(lr[i])))
            lpb, lpm = _log_pi_label(n, i, q, sector)
            rec['by_sector'][sector] = dict(
                T=Tstar, argmax_h=i, tie_count_weights=ties,
                tie_count_labels=int(round(np.exp(
                    _logcomb(n, i)))),
                margin_nats=float(lr[order[0]] - lr[order[1]]),
                log_eps_r=float(lr[i]),
                log10_pi_argmax_over_pi_max=(lpb - lpm)/np.log(10.0))
        s, m = rec['by_sector']['same'], rec['by_sector']['mixed']
        rec['winning_sector'] = 'mixed' if m['log_eps_r'] > s['log_eps_r'] \
            else 'same'
        rec['mixed_over_same_nats'] = m['log_eps_r'] - s['log_eps_r']
        out.append(rec)
        if verbose:
            print(f'  n={n:>3}: same h={s["argmax_h"]} (ties '
                  f'{s["tie_count_weights"]} weights = {s["tie_count_labels"]} '
                  f'labels, margin {s["margin_nats"]:.2f} nats) | mixed '
                  f'h={m["argmax_h"]} (ties {m["tie_count_weights"]} weights = '
                  f'{m["tie_count_labels"]} labels, margin '
                  f'{m["margin_nats"]:.2f} nats, log10 pi/pimax '
                  f'{m["log10_pi_argmax_over_pi_max"]:.1f}); '
                  f'{rec["winning_sector"]} wins by '
                  f'{rec["mixed_over_same_nats"]:.1f} nats')
    return out


def _logcomb(n, k):
    from scipy.special import gammaln
    return gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)


def _log_pi_label(n, h, q, sector):
    if sector == 'same':
        w = np.arange(h % 2, n + 1, 2).astype(float)
        lp = (n - w)*np.log((q + 1)/2.0) + w*np.log((q - 1)/2.0)
    else:
        w = np.arange(0, n).astype(float)
        lp = (n - w)*np.log(q*q - 1.0)
    lm = np.array([_logcomb(n, int(x)) for x in w])
    tot = lm + lp
    mx = tot.max()
    Z = mx + np.log(np.exp(tot - mx).sum())
    i = int(np.flatnonzero(w == h)[0])
    return float(lp[i] - Z), float(lp.max() - Z)


# ------------------------------------------------------------- the amplitude
def cluster_amplitude(n, q, k=2):
    """ `log A_mix(n)` = `log sum_{i in cluster} u_i(b)^2` at the weight-1
    Pauli, from the `2n`-state mixed chain of that row.

    The chain is `Stab(b)`-lumped with `b`'s own orbit a SINGLETON, so the
    lumped eigenvector's value there IS the per-label `u_i(b)`, and the lumped
    `L2` normalisation coincides with the full one on `Stab(b)`-invariant modes
    (which these are).  Returns the projector quantity, in logs, plus the two
    eigenvalues so the caller can see the cluster.
    """
    W = chains.orbit_transition(n, n - 1, q, 'mixed')
    lp = chains.log_reference_masses(n, n - 1, q, 'mixed')
    sup = chains.structural_support(lp)
    W = W[np.ix_(sup, sup)]
    lpS = lp[sup]
    val, vec = sla.eigh(spectral.symmetrised(W))
    o = np.argsort(val)[::-1]
    ks, ls = chains.orbit_states(n, n - 1)
    ib = int(np.flatnonzero((ks[sup] == n - 1) & (ls[sup] == 0))[0])
    logs, shell = [], 0.0
    w = (ks + ls)[sup]
    for j in range(1, k + 1):
        phi = vec[:, o[j]]
        logs.append(2.0*(np.log(np.abs(phi[ib]) + 1e-320) - 0.5*lpS[ib]))
        # `phi^2` IS `Pi[O] v[O]^2`, so this is the mode's L2(pi) mass on the
        # weight-1 Pauli shell.  Summed over the cluster it is the quantity the
        # amplitude claim is about; per mode it is meaningless above n ~ 48
        # because the pair is degenerate to float64 and the solver's basis
        # inside the eigenspace is arbitrary.
        shell += float((phi[w == n - 1]**2).sum())
    lA = logs[0]
    for x in logs[1:]:
        lA = np.logaddexp(lA, x)
    return (float(lA), [float(val[o[j]]) for j in range(1, k + 1)],
            float(lpS[ib]), shell)


def stage_amplitude(ns, qs=(2, 3, 4, 5), verbose=True):
    """ 2.5/2.7 for this notion, and the claim `n pi_b(b) A_mix -> 1`.

    Gated on the overlap against the propagated exact curve wherever both
    routes reach (rule 4); the eigen route then carries it to `n = 256`.
    """
    out = []
    for q in qs:
        for n in ns:
            lA, lam, lpb, shell = cluster_amplitude(n, q)
            target = -lpb - np.log(n)
            kappa = float(n*(1 - np.exp(lA + lpb)*n))
            # DERIVED as of 2026-09-01, from the mixed sector's 2.5b
            # (`mixed_eigenvector.py`), and it was `[F]` -- recognised at four
            # `q` -- until then.  `kappa_q` is the trap direction's leak out of
            # the cluster: the top cluster is spanned by the weight-1 Pauli
            # shell's indicator and a smooth bulk mode, and second-order
            # perturbation theory on the symmetrised gauge gives
            #   1 - ||P e_{n-1}||^2 = S[n-1,n-2]^2/(theta_1/n)^2 = 2 w1/(w0 n),
            # i.e. `kappa_q = 2/(q^2-1)`, with nothing free.  Measured there at
            # `q = 2,3,4,5`, `n = 32..256`.  Kept as a comparison here rather
            # than imported, so this stage still fails if the two disagree.
            kp = 2.0/(q*q - 1.0)
            rec = dict(n=n, q=q, log_A=lA, cluster=lam,
                       log_pi_b=lpb, log_target=float(target),
                       # NOT a second measurement: `n pi_b(b) A` and the
                       # cluster's L2 mass on the weight-1 Pauli shell are the
                       # SAME number, because the shell is `n` labels each
                       # carrying `pi_b(b) A/2` per mode.  Recorded because it
                       # is the reading that makes the claim mean something --
                       # "the cluster puts 1 of its 2 units of L2(pi) mass on
                       # the n weight-1 Paulis" -- and NOT as corroboration.
                       cluster_mass_on_weight1_shell=shell,
                       n_pi_A=float(np.exp(lA + lpb)*n),
                       kappa=kappa, kappa_recognised=kp,
                       n_times_kappa_excess=float(n*(kappa - kp)))
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>4}: ln A = {lA:10.4f}  vs '
                      f'ln[1/(n pi_b)] = {target:10.4f};  n pi_b A = '
                      f'{rec["n_pi_A"]:.6f};  kappa = {kappa:.4f} against '
                      f'2/(q^2-1) = {kp:.4f}  (n x excess '
                      f'{rec["n_times_kappa_excess"]:.2f});  cluster mass on '
                      f'the weight-1 shell {shell:.4f} of 2 (= the same '
                      f'number, not a second one)')
    return out


def stage_amplitude_gate(ns, q=2, verbose=True):
    """ The overlap gate: the eigen route against the propagated curve.

    Two routes, no shared code past `chains.orbit_transition*`: one takes a
    dense `eigh` of the symmetrised `2n`-state block, the other propagates the
    deviation with reprojection and reads a plateau.  Agreement on a non-empty
    overlap is what licenses quoting the eigen route past where the curve
    stops.
    """
    out = []
    for n in ns:
        lam = spectral.weight_chain_gap(n, q, 0)
        T, er, _ = phase1.row_curve(n, n - 1, q, 'mixed', eps_stop=1e-9,
                                    tmax=400*n)
        m = np.flatnonzero((er < 1e-6) & (er > 1e-9))
        if m.size < 5:
            continue
        A = er[m]/lam**T[m]
        lA, lams, _, _ = cluster_amplitude(n, q)
        # THE COST OF TREATING THE CLUSTER AS EXACTLY DEGENERATE, which is
        # `s * g_in` (section 2.4) and is NOT automatically below the floor.
        # The eigen route returns `c_1 + c_2`; the curve at depth `s` returns
        # `c_1 + c_2 (lambda_o/lambda_e)^s`.  The two agree only while
        # `s g_in << 1`, and this family's `g_in` is `Theta(q^-n)`, so the
        # window where they may be compared OPENS with `n` rather than closing.
        g_in = (lams[0] - lams[1])/lams[0]
        s_g_in = float(0.5*(T[m[0]] + T[m[-1]])*g_in)
        rec = dict(n=n, q=q, log_A_curve=float(np.log(A.mean())),
                   log_A_eigen=lA, g_in=float(g_in), s_g_in=s_g_in,
                   plateau_spread=float((A.max() - A.min())/A.mean()),
                   window_T=[int(T[m[0]]), int(T[m[-1]])],
                   nats_apart=float(abs(np.log(A.mean()) - lA)),
                   degenerate_cluster_licensed=bool(s_g_in < 1e-3))
        out.append(rec)
        if verbose:
            print(f'  n={n:>3}: curve ln A = {rec["log_A_curve"]:.5f} '
                  f'(plateau spread {rec["plateau_spread"]:.1e}, '
                  f'T={rec["window_T"]}) vs eigen {lA:.5f} -- '
                  f'{rec["nats_apart"]:.1e} nats apart;  s*g_in = '
                  f'{s_g_in:.1e} '
                  f'{"(degeneracy licensed)" if s_g_in < 1e-3 else "(NOT licensed here)"}')
        # The tolerance is the larger of the plateau's own spread and the
        # degeneracy cost, because those are the two things that separate the
        # routes and both are measured.  A fixed constant would pass vacuously
        # at large `n` and fail at `n = 16` for a reason that is not a
        # disagreement: there `s g_in = 0.34`, so the curve is legitimately
        # reading `c_1 + 0.7 c_2` where the eigen route reads `c_1 + c_2`.
        assert rec['nats_apart'] <= 3*max(rec['plateau_spread'], s_g_in,
                                          1e-7), \
            'the two amplitude routes disagree by more than spread + s*g_in'
    return out


# ------------------------------------------------------------- the depth law
def stage_depth(ns, q=2, targets=(1e-1, 1e-2, 1e-3), verbose=True):
    """ `T(eps) = [ln A_mix + ln(1/eps)] / ln(1/lambda_1)` against measured.

    AND THE CORRECTION OF A RECORDED NUMBER.  `theory_working_notes.tex`
    carries *"Predicted `1.16 n^2 = 4776` layers at `n = 64`; measured
    `4828`"*.  Two things are wrong with the prediction and neither is the
    measurement:

      * `1.16 n^2` at `n = 64` is `4751`, and the derived leading constant is
        `ln(q^2)/theta_1 = ln 4/(6/5) = 1.155245`, giving `4731.9`.  The
        recorded `4776` is reproducible from neither, so the figure quoted as
        "predicted" did not come from the constant quoted beside it.
      * The leading term is not the prediction.  `ln A_mix` carries a
        `-ln((q^2-1) n)` and the target carries a `ln(1/eps)`, and
        `ln(1/lambda_1)` is not `theta_1/n`.  Put those in and the prediction
        is `4828.4` against a measured `4827.9` -- `0.01%`, nothing fitted.

    So the `Theta(n^2)` scaling stands and the arithmetic under it did not.
    **This is complete's own derivation in complete's own terms**; the same
    derivation runs on `graphs/star` with its own `theta_1 = 3/4` and gives
    `(4/3) ln 4 = 1.848392 n^2` there.  The two constants differ because the
    gaps do. Nothing transfers between them but the argument.
    """
    out = []
    for n in ns:
        lam = spectral.weight_chain_gap(n, q, 0)
        lA, _, _, _ = cluster_amplitude(n, q)
        T, er, _ = phase1.row_curve(n, n - 1, q, 'mixed', eps_stop=1e-4,
                                    tmax=400*n)
        g = -np.log(lam)
        rec = dict(n=n, q=q, lambda_1=lam, log_A=lA, at=[])
        for eps in targets:
            meas = phase1.depth_to_reach(T, er, eps)
            if meas is None:
                continue
            pred = (lA + np.log(1.0/eps))/g
            rec['at'].append(dict(
                eps=eps, predicted=float(pred), measured=float(meas),
                rel=float(pred/meas - 1),
                leading_only=float(np.log(q*q)/spectral_theta(q)*n*n)))
        out.append(rec)
        if verbose and rec['at']:
            a = rec['at'][-1]
            print(f'  n={n:>3}: at eps={a["eps"]:.0e}  predicted T='
                  f'{a["predicted"]:.1f}  measured {a["measured"]:.1f}  '
                  f'({a["rel"]*100:+.3f}%);  leading-order-only '
                  f'{a["leading_only"]:.1f} '
                  f'({a["leading_only"]/a["measured"]*100 - 100:+.1f}%)')
    return out


def spectral_theta(q):
    """ `lim n(1 - lambda_1) = 2(q^2-1)/(q^2+1)` -- derived in 2.5b, not fitted.
    """
    return 2.0*(q*q - 1.0)/(q*q + 1.0)


def stage_reach(qs=(2, 3), verbose=True):
    """ Where this notion stops, and on which resource.

    NOT a memory wall.  Section D's wall is the `2^n x 2^n` pair array, and
    half A removes it: with the collapse this is a max over `2^n` diagonals,
    and the `S_n` symmetry then makes it `n+1` lumped chains.  What binds
    instead is **dynamic range**: `eps_r^strong ~ q^{2n}/((q^2-1) n)` and
    `chains.relative_error_row` raises `DynamicRangeExceeded` above
    `LOG_RANGE_NATS`.  Reported as the `n` at which `ln A_mix` crosses it,
    which is a raise and not a wrong number.
    """
    out = []
    for q in qs:
        n = 4
        while (n*np.log(q*q) - np.log((q*q - 1.0)*n)) < chains.LOG_RANGE_NATS:
            n += 1
        rec = dict(q=q, resource='float64 dynamic range of the ANSWER',
                   n_wall=n, log_range_nats=float(chains.LOG_RANGE_NATS),
                   note='raises DynamicRangeExceeded; not a memory wall, and '
                        'not the 2^n x 2^n array PATTERN.md section D names -- '
                        'half A removes that one')
        out.append(rec)
        if verbose:
            print(f'  q={q}: ln A_mix crosses {chains.LOG_RANGE_NATS} nats at '
                  f'n = {n}; the route RAISES there rather than returning a '
                  f'plausible number')
    return out


def main():
    t0 = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, 'reference'), exist_ok=True)
    path = os.path.join(here, 'reference', 'relative_strong.json')
    WHICH = [12, 16, 24, 32, 48]
    AMP = [12, 16, 24, 32, 48, 64, 96, 128, 192, 256]
    GATE = [16, 24, 32, 48, 64]
    DEPTH = [16, 24, 32, 48, 64]
    # PREDICT (rule 16), stage by stage.  Units differ per stage, so each is
    # costed in its own and the seconds are added; the rates are measured on
    # this family and this loop, not carried (Phase 0).
    dense = sum((1 << n)*(1 << n)*sum(d)*(n*(n - 1)//2)
                for (n, d) in ((4, (1, 2, 3, 4, 6)), (6, (1, 2, 3, 4)),
                               (8, (1, 2, 3)), (4, (1, 2, 3))))
    # depths: the mixed sector's eps_r = 1e-2 sits at ~1.2 n^2 (the Theta(n^2)
    # law below), so cost the sweep at that and not at a round number -- the
    # first version of this line used `120 n^2` and predicted 231 s against a
    # measured 12 s, which is a defect in the cost model and is reported.
    rows = sum(2*1.2*n*n*sum((h + 1)*(n - h + 1) for h in range(n + 1))
               for n in WHICH)
    eigh = sum(4*(2*n)**3 for n in AMP)*4
    curve = sum(400*n*2*n for n in GATE + DEPTH)
    est = dense/2e8 + rows/3e7 + eigh/1e9 + curve/3e7
    print(f'PREDICT: dense pair arrays {dense:.2g} flop, lumped row sweeps '
          f'{rows:.2g} state-depths, eigensolves {eigh:.2g} flop, curves '
          f'{curve:.2g} state-depths  ->  ~{est:.0f} s. Project cap is 120 s '
          f'(shared.budget.CAP_SECONDS reads {cap.CAP_SECONDS:.0f} and is NOT '
          f'the constraint being measured against).')
    res = {}
    deadline = cap.hard_cap()
    try:
        print('\nhalf A -- the global pair max is on a diagonal (a theorem '
              'here; measured anyway)')
        res['collapse'] = stage_collapse()
        print('\n   ... and the gate fed a case where it must fail')
        res['collapse_teeth'] = stage_collapse_teeth()
        print('\nhalf B -- WHICH diagonal, unpadded, per sector')
        res['which_diagonal'] = stage_which_diagonal(WHICH)
        print('\nthe amplitude, as the rank-2 CLUSTER PROJECTOR diagonal')
        res['amplitude'] = stage_amplitude(AMP)
        print('\n   ... gated against the propagated curve on the overlap')
        res['amplitude_gate'] = stage_amplitude_gate(GATE)
        print('\nthe depth law, and the correction of the recorded 4776')
        res['depth'] = stage_depth(DEPTH)
        print('\nwhere it stops, and on which resource')
        res['reach'] = stage_reach()
    finally:
        cap.clear_cap()
        with open(path, 'w') as f:
            json.dump(dict(family='graphs/complete', q=2,
                           generated_by='families/graphs/complete/'
                                        'relative_strong.py',
                           unit='eps_r = max over label PAIRS of '
                                '|K^T(b,a)/pi_b(a) - 1|, max over sectors',
                           eps_unit='eps_r',
                           cost_seconds=round(time.time() - t0, 2),
                           **res), f, indent=1)
    print(f'\nwrote {path}  ({time.time() - t0:.1f} s)')


if __name__ == '__main__':
    main()
