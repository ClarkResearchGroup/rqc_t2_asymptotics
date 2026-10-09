#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
HOW FAR THE LABEL SEARCH IS IDENTIFIED, not how far the chain can be run.

    python families/graphs/complete/reach.py            # default n grid
    python families/graphs/complete/reach.py 192 256    # one script per size

--------------------------------------------------------------------------
THE TWO WALLS, AND ONLY ONE OF THEM BINDS
--------------------------------------------------------------------------
This family COMPUTES far.  `additive.mixed_curve` reaches `n = 8192` in 46 s,
`weight_chain_curve` reaches `n = 2470` before its answer leaves float64, and
`weight_chain_spectrum` reaches `n = 12000`.  None of that is the reach of a
NOTION.  Every notion here except `anticoncentration` is a maximum over query
labels, so the recorded value is the notion only as far as *which label attains
the max* is established.  That step -- `perfect_matching` calls it
`identified_to` -- is a search over `n+1` query weights, and it is the wall.

Before this file the search was done by EXHAUSTIVE propagation of all `n+1`
rows: `additive.stage_argmax` (both sectors, `n <= 64`) and
`relative_strong.stage_which_diagonal` (both sectors, `n <= 48`, and at ONE
depth).  Its cost is `O(n^3)` states per depth times the depth of interest,
which is `Theta(n log n)` for the additive notions and `Theta(n^2)` for the
relative ones -- so the relative search is `O(n^5)` and stops near `n = 140`
inside the cap.

--------------------------------------------------------------------------
WHAT THIS FILE DOES INSTEAD: A T-INDEPENDENT EXCLUSION CERTIFICATE
--------------------------------------------------------------------------
Write `g_h(T) = K^T(b,b)/pi_b(b) - 1` for a query label `b` of weight `h`.
Three facts, in order, and each one is already established in this family:

  (P) THE LAYER IS PSD.  `edge_averaged` makes a layer a uniform average of
      tensor products of orthogonal projectors, so the `pi`-symmetrised label
      kernel is PSD at every depth (`relative_strong.py`, half A; the
      Gram-collapse lemma).  Measured again here on every lumped chain --
      `stage_psd`, min eigenvalue `>= 0` at `n <= 32`, `q = 2,3`, both sectors,
      every `h`.  Hence

          g_h(T) = sum_{m >= 1} lam_m^T c_{h,m},     c_{h,m} >= 0,

      a sum of NON-NEGATIVE terms.  Two consequences, and the second is the
      one this file is built on:

          g_h(T)  <=  lam_1^(T - Tp) g_h(Tp)          for every T >= Tp,      (1)
          g_h  never cancels, so it has no floor of the kind an `l1` readout has.

  (A) HALF A.  The global pair max sits on a diagonal, so
      `eps_r(h, T) = g_h(T)` exactly -- the relative notions ARE this quantity.
      A theorem for this layer rule, not a measurement.

  (C) CAUCHY-SCHWARZ.  `2 TVD(h,T) <= sqrt(chi2(h,T)) = sqrt(g_h(2T))`, so
      with (1),

          eps_a(h,T)  <=  lam_1^T sqrt( g_h(Tp) lam_1^(-Tp) ).               (2)

Now put `alpha_h = g_h(Tp) lam_1^(-Tp)` -- ONE number per row, from a sweep to
the SHALLOW depth `Tp` only -- and `beta(T) = eps(h*, T) lam_1^(-T)` for the
candidate argmax row `h*`, whose chain has `O(n)` states and is therefore free
to any depth.  Both (1) and (2) then read

    row h can never overtake h* at any depth in [Tp, Tdeep]
        <=>   alpha_h  <  min_{Tp <= T <= Tdeep} beta(T),

which is a comparison of two `T`-INDEPENDENT numbers.  **The expensive sweep is
over `Tp ~ 3n` depths and the claim it licenses covers `Tdeep ~ 1.3 n^2` of
them.**  That ratio is the whole speedup and it grows like `n`.

WHAT IT COSTS, stated because a speedup without a cost is uncharacterised:

  * the relative side loses nothing -- `alpha` and `beta` are the same
    functional the exhaustive route reads, and the survivor set was `{h*}`
    exactly at every size measured;
  * **the additive side loses the `sqrt`.**  (C) is Cauchy-Schwarz, so the
    additive exclusion is about half as many nats as the relative one and
    leaves 30-40% of the rows standing (`n = 128, q = 2`: 38 of 129).  Those
    survivors still need the exhaustive sweep.  The additive certificate is a
    3x pruning, not an identification;
  * it certifies an INTERVAL of depths, `[Tp, Tdeep]`, and says nothing below
    `Tp`.  Below `Tp` the exhaustive sweep is cheap because `Tp` is small;
  * `lam_1` enters as an UPPER bound (a larger `lam_1` weakens (1) and (2) but
    keeps them true), and it is taken from the `h = floor(n/2)` chain, which by
    the branching rule carries **every distinct eigenvalue** of the `2^n`
    kernel (`spectral.py`'s module docstring, gated at `n = 6, 8`).  So no
    isotypic assumption and no appeal to the unexplained
    `lam_1(mixed) = lam_1(same, even)` coincidence enters here.  `stage_lambda`
    reports that coincidence as a by-product, now at `n <= 256` where the
    README has it at `n <= 20`.

--------------------------------------------------------------------------
THE CERTIFICATE IS SHOWN FIRING, TWICE, IN THE COMMIT THAT ADDS IT
--------------------------------------------------------------------------
`stage_negative_controls`:

  1. **The family's own exception.**  At `n = 4` and `n = 6` the same-sign
     argmax is `h = n`, not `h = 0` (`reference/additive.json`).  Fed `h* = 0`
     there, the certificate REFUSES to reduce to `{0}` and its survivor set
     contains the true argmax: `{0, 2, 4}` at `n = 4` and `{0, 6}` at `n = 6`,
     collapsing to `{0}` from `n = 8`.  It finds the exception without being
     told it exists.
  2. **A wrong `h*`.**  Fed `h* = n-2` in the mixed sector it returns
     `{n-3, n-2, n-1}` -- it never certifies the wrong row alone and it never
     excludes the true one.

A certificate that only ever returns one survivor has not been shown to be
capable of returning two.
"""

import json
import os
import sys
import time

import numpy as np
import scipy.sparse.linalg as spl

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import budget as cap                                   # noqa: E402
from families.graphs.complete import chains                        # noqa: E402
from families.graphs.complete import spectral                      # noqa: E402

#: Depth of the shallow all-`h` sweep, as a multiple of `n`.  MEASURED, per
#: sector, not chosen: the mixed sector's cluster separates from the rest of
#: the spectrum in `~2n` layers and the same-sign sector needs `6n` at
#: `n <= 128` and `8n` at `n = 192` (`working_notes.md`).  A `Tp` too small is
#: not an error -- it returns more survivors, never fewer.
TP_MULT = {'mixed': 3, 'same': 8}

#: Depth to which the claim is made, as a multiple of `n` or `n^2`.  The
#: relative notions' band sits at `T ~ 1.16 n^2` in the mixed sector, so a
#: certificate quoted to `34n` would not cover the depth the number is read at
#: -- which is exactly the gap `stage_which_diagonal` leaves.
TDEEP = {'mixed': lambda n: int(1.3*n*n), 'same': lambda n: 16*n}


def home_index(n, h):
    """ The orbit holding `b` itself.  `chains.initial_masses` puts `delta_b`
    at `(k, l) = (h, 0)`, NOT at `(0, 0)`; `idx = k(n-h+1) + l`.

    Reading the diagonal at `(0,0)` instead returns a number that is negative
    for most `h` (so `log g` is `-inf`) and reports the same-sign answer in the
    mixed sector -- it looks like a violation of half A rather than like an
    indexing slip, which is why the index is a named function and not a `0`.
    """
    return h*(n - h + 1)


def lambda_global(n, q, sector, k=3):
    """ The largest eigenvalue below `1` of the FULL `2^n` kernel in `sector`,
    from the `h = floor(n/2)` orbit chain.

    LICENSED BY THE BRANCHING RULE, NOT BY A COINCIDENCE.  `spec(K|W_b)` is the
    union over `j <= min(h, n-h)` of `spec(B_j)`, each value once (Gelfand
    pair), so at `h = floor(n/2)` every distinct eigenvalue of the `2^n` kernel
    is present.  `spectral.stage_gate` checks that against the dense route at
    `n = 6, 8`, both sectors.

    Sparse, on the symmetrised chain `S_ij = sqrt(W_ij W_ji)` built from the
    kernel and never from `pi` (`PATTERN.md` 2.5).  0.14 s at `n = 192`,
    1.4 s at `n = 384`; the dense `eigh` `spectral.class_spectrum` uses would
    be a `9409 x 9409` factorisation at `n = 192`.
    """
    h = n//2
    W = chains.orbit_transition_sparse(n, h, q, sector)
    ks, ls = chains.orbit_states(n, h)
    if sector == 'same':
        mask = ((ks + ls) & 1) == 0
    elif sector == 'mixed':
        mask = ~((ks == h) & (ls == n - h))
    else:
        raise ValueError(sector)
    idx = np.flatnonzero(mask)
    M = W[idx][:, idx].tocsr()
    S = M.multiply(M.T)
    S.data = np.sqrt(np.maximum(S.data, 0.0))
    ev = spl.eigsh(S.tocsr(), k=k, which='LA', return_eigenvectors=False,
                   tol=0)
    return np.sort(np.asarray(ev, dtype=float))[::-1]


def row_readouts(n, h, q, sector, T):
    """ `(log g_h(t), eps_a(h,t))` for `t = 1..T`, from ONE propagation.

    `g` is returned in LOGS and read as `log w[home] - log Pi[home]`, never as
    a ratio of two floats.  `Pi[home]` is `~q^(-2n)` and underflows to `0.0`
    from `n ~ 538`, at which point the ratio route returns `inf` and the log
    route is unharmed -- SP3's rule that a dynamic-range wall belongs to the
    (route, READOUT) pair, applied before it bites rather than after.

    `eps_a = |w|_1` (not `2 x TVD` computed as `2 * 0.5 * |w|_1`; same number,
    one fewer place to drop the factor 2).
    """
    W = chains.orbit_transition_sparse(n, h, q, sector).T.tocsr()
    lp = chains.log_reference_masses(n, h, q, sector)
    Pi = np.exp(lp)
    lc, le, d = chains.support_gate(n, h, sector, lp)
    if d > 1e-9:
        raise AssertionError(f'support gate failed at n={n} h={h} {sector}')
    w = chains.initial_masses(n, h) - Pi
    j = home_index(n, h)
    lpj = lp[j]
    g = np.empty(T)
    a = np.empty(T)
    for t in range(T):
        w = W @ w
        w -= w.sum()*Pi
        g[t] = (np.log(w[j]) - lpj) if w[j] > 0 else -np.inf
        a[t] = float(np.abs(w).sum())
    return g, a


def certificate(n, q, sector, hstar, Tp=None, Tdeep=None, lam=None):
    """ The exclusion certificate.  Returns a dict; nothing is printed.

    `alpha[h] = log g_h(Tp) - Tp log lam_1` and
    `beta_r = min_{Tp<=T<=Tdeep} [log g_hstar(T) - T log lam_1]`, so
    `alpha[h] < beta_r` excludes row `h` from the RELATIVE max at every depth
    in `[Tp, Tdeep]`.  The additive form is `alpha[h]/2 < beta_a`.

    `survivors_relative == [hstar]` is the certificate closing.  Anything else
    is it declining, and declining is a legitimate output -- see
    `stage_negative_controls`.
    """
    Tp = Tp if Tp is not None else TP_MULT[sector]*n
    Tdeep = Tdeep if Tdeep is not None else TDEEP[sector](n)
    if lam is None:
        lam = float(lambda_global(n, q, sector)[1])
    # up by one ulp-ish: lam enters as an UPPER bound, and `eigsh` returns it
    # to ~1e-15, so nudging it up keeps (1) and (2) true under solver error.
    L = np.log(lam*(1.0 + 1e-12))
    g, a = row_readouts(n, hstar, q, sector, Tdeep)
    Tg = np.arange(1, Tdeep + 1)
    beta_r = float((g - L*Tg)[Tp - 1:].min())
    beta_a = float((np.log(a) - L*Tg)[Tp - 1:].min())
    alpha = np.array([row_readouts(n, h, q, sector, Tp)[0][-1] - L*Tp
                      for h in range(n + 1)])
    sr = [h for h in range(n + 1) if alpha[h] >= beta_r]
    sa = [h for h in range(n + 1) if 0.5*alpha[h] >= beta_a]
    off = np.delete(alpha, hstar)
    # THE MARGIN TO REPORT IS THE ONE THE EXCLUSION USES, and it is not
    # `alpha[h*] - alpha[runner-up]`.  The threshold is `beta_r`, and
    # `alpha[h*] >= beta_r` holds by construction (`beta_r` is a minimum over a
    # window containing `Tp`), so a margin measured against `alpha[h*]` is
    # ~0 whatever the runner-up does and says nothing.  What can go wrong is a
    # runner-up rising ABOVE `beta_r`, so the margin is `beta_r - max_{h != h*}
    # alpha[h]`: the number of nats of slack every excluded row has.
    return dict(n=n, q=q, sector=sector, hstar=hstar, Tp=Tp, Tdeep=Tdeep,
                lambda_1=lam, beta_relative=beta_r, beta_additive=beta_a,
                alpha_hstar=float(alpha[hstar]),
                alpha_runner_up=float(off.max()),
                runner_up_h=int(np.delete(np.arange(n + 1), hstar)[off.argmax()]),
                survivors_relative=sr, survivors_additive=sa,
                closes_relative=(sr == [hstar]),
                closes_additive=(sa == [hstar]),
                exclusion_margin_nats=float(beta_r - off.max()),
                additive_pruning_factor=float((n + 1)/max(len(sa), 1)),
                log_eps_r_at_Tdeep=float(g[-1]))


# ------------------------------------------------------------------ stages
def stage_psd(ns=(6, 8, 12, 16, 24, 32), qs=(2, 3), verbose=True):
    """ (P), measured: every lumped chain is PSD in the `pi` gauge.

    This is the hypothesis (1) rests on, and it is the ONLY thing between the
    certificate and a wrong exclusion -- one negative eigenvalue and `g_h` is
    no longer a sum of non-negative terms, so it can rise again after `Tp`.
    Reported as the minimum over EVERY `h`, not at one `h`.
    """
    out = []
    for n in ns:
        for q in qs:
            for sector in ('same', 'mixed'):
                worst, at = np.inf, None
                for h in range(n + 1):
                    W = chains.orbit_transition(n, h, q, sector)
                    lp = chains.log_reference_masses(n, h, q, sector)
                    live = np.isfinite(lp) & (lp > -700)
                    if live.sum() < 2:
                        continue
                    Wl = W[np.ix_(live, live)]
                    ll = lp[live]
                    S = Wl*np.exp(0.5*(ll[:, None] - ll[None, :]))
                    m = float(np.linalg.eigvalsh(0.5*(S + S.T)).min())
                    if m < worst:
                        worst, at = m, h
                out.append(dict(n=n, q=q, sector=sector,
                                min_eigenvalue=worst, at_h=at))
                if verbose:
                    print(f'  n={n:>3} q={q} {sector:>5}: min eigenvalue over '
                          f'all h = {worst:+.3e} (h={at})')
    return out


def stage_lambda(ns, q=2, verbose=True):
    """ `lam_1` from the branching route, both sectors, and the spectral
    coincidence as a by-product.

    `README.md` item 3(b) records `lam_1(mixed) = lam_1(same, even)` as
    measured at `n = 8..20` and UNEXPLAINED.  It is not an input to anything
    here -- the certificate takes each sector's own `lam_1` -- so measuring it
    at larger `n` costs nothing and extends a recorded range.
    """
    out = []
    for n in ns:
        t0 = time.time()
        es = lambda_global(n, q, 'same')
        em = lambda_global(n, q, 'mixed')
        ref = spectral.weight_chain_gap(n, q, 0)
        rec = dict(n=n, q=q, lambda_1_same=float(es[1]),
                   lambda_2_same=float(es[2]),
                   lambda_1_mixed=float(em[1]),
                   lambda_2_mixed=float(em[2]),
                   weight_chain_gap_even=float(ref),
                   d_same_vs_weight_chain=float(es[1] - ref),
                   d_mixed_vs_same=float(em[1] - es[1]),
                   d_mixed_pair=float(em[1] - em[2]),
                   seconds=round(time.time() - t0, 3))
        out.append(rec)
        if verbose:
            print(f'  n={n:>4}: lam_1 same {es[1]:.15f} mixed {em[1]:.15f}; '
                  f'mixed-same {rec["d_mixed_vs_same"]:+.2e}; weight_chain '
                  f'{rec["d_same_vs_weight_chain"]:+.2e}; mixed pair split '
                  f'{rec["d_mixed_pair"]:.2e}  ({rec["seconds"]:.2f} s)')
    return out


def stage_gate(ns=(32, 48, 64), q=2, verbose=True):
    """ The certificate against the EXHAUSTIVE all-`h` sweep, at every depth
    in `[Tp, Tdeep]` -- not at one depth, and not at the cheapest size.

    SP4's standing question: *does this gate's instance size reach the regime
    the failure lives in?*  The failure mode being gated is "an excluded row
    overtakes `h*` at a depth nobody looked at", so the gate compares at EVERY
    depth on the grid, and the mixed grid runs to `1.3 n^2` -- eight times past
    where `stage_which_diagonal` reads.
    """
    out = []
    for n in ns:
        for sector, hstar in (('same', 0), ('mixed', n - 1)):
            c = certificate(n, q, sector, hstar)
            T = c['Tdeep']
            G = np.full((n + 1, T), -np.inf)
            for h in range(n + 1):
                G[h] = row_readouts(n, h, q, sector, T)[0]
            am = np.argmax(G[:, c['Tp'] - 1:], axis=0)
            bad = int(np.count_nonzero(am != hstar))
            srt = np.sort(G[:, c['Tp'] - 1:], axis=0)
            rec = dict(n=n, q=q, sector=sector, hstar=hstar, Tp=c['Tp'],
                       Tdeep=T, survivors_relative=c['survivors_relative'],
                       depths_where_true_argmax_is_not_hstar=bad,
                       min_margin_nats=float((srt[-1] - srt[-2]).min()),
                       agrees=(bad == 0 and c['survivors_relative'] == [hstar]))
            out.append(rec)
            if verbose:
                print(f'  n={n:>3} {sector:>5}: exhaustive argmax != h*={hstar}'
                      f' at {bad} of {T - c["Tp"] + 1} depths; certificate '
                      f'survivors {c["survivors_relative"]}; smallest '
                      f'exhaustive margin {rec["min_margin_nats"]:.3f} nats '
                      f'-> {"AGREE" if rec["agrees"] else "DISAGREE"}')
    return out


def stage_negative_controls(q=2, verbose=True):
    """ The certificate declining, on two cases where it must.

    House rule: a guard either demonstrates itself firing in the commit that
    adds it, or is marked unvalidated.  Control 1 is not synthetic -- it is
    this family's own recorded `n = 4, 6` same-sign exception.
    """
    out = []
    for n in (4, 6, 8, 12):
        c = certificate(n, q, 'same', 0)
        T = c['Tdeep']
        G = np.array([row_readouts(n, h, q, 'same', T)[0]
                      for h in range(n + 1)])
        truth = sorted({int(x) for x in np.argmax(G[:, c['Tp'] - 1:], axis=0)})
        rec = dict(control='family own n=4,6 same-sign exception', n=n, q=q,
                   sector='same', hstar=0,
                   survivors=c['survivors_relative'], true_argmax=truth,
                   closes=c['closes_relative'],
                   contains_truth=all(t in c['survivors_relative']
                                      for t in truth))
        out.append(rec)
        if verbose:
            print(f'  n={n:>3} same h*=0: survivors {rec["survivors"]}, true '
                  f'argmax {truth} -> closes={rec["closes"]}, contains the '
                  f'truth={rec["contains_truth"]}')
    for n in (32, 48):
        c = certificate(n, q, 'mixed', n - 2)
        rec = dict(control='hstar deliberately wrong (n-2 for n-1)', n=n, q=q,
                   sector='mixed', hstar=n - 2,
                   survivors=c['survivors_relative'],
                   true_argmax=[n - 1], closes=c['closes_relative'],
                   contains_truth=(n - 1) in c['survivors_relative'])
        out.append(rec)
        if verbose:
            print(f'  n={n:>3} mixed h*=n-2: survivors {rec["survivors"]} -> '
                  f'closes={rec["closes"]} (must be False), contains the true '
                  f'n-1={rec["contains_truth"]} (must be True)')
    return out


def stage_reach(ns, qs=(2,), verbose=True):
    """ Where the certificate closes, per `n`, per `q`, per sector, with the
    wall clock and the peak RSS beside it. """
    import resource
    out = []
    for q in qs:
        for n in ns:
            for sector, hstar in (('same', 0), ('mixed', n - 1)):
                t0 = time.time()
                c = certificate(n, q, sector, hstar)
                c['seconds'] = round(time.time() - t0, 2)
                c['peak_rss_gib'] = round(
                    resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**30, 3)
                out.append(c)
                if verbose:
                    print(f'  n={n:>4} q={q} {sector:>5}: relative '
                          f'{"CLOSES on h*=%d" % hstar if c["closes_relative"] else "survivors %s" % c["survivors_relative"][:6]}'
                          f', every excluded row is {c["exclusion_margin_nats"]:.3f}'
                          f' nats clear; additive survivors '
                          f'{len(c["survivors_additive"])}'
                          f' of {n + 1} ({c["additive_pruning_factor"]:.1f}x); '
                          f'Tp={c["Tp"]} Tdeep={c["Tdeep"]}; '
                          f'{c["seconds"]:.1f} s, {c["peak_rss_gib"]:.2f} GiB')
    return out


def main():
    t0 = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, 'reference'), exist_ok=True)
    path = os.path.join(here, 'reference', 'reach.json')
    ns = [int(x) for x in sys.argv[1:]] or [32, 48, 64, 80, 96, 128, 192]
    LAM = [n for n in (48, 96, 192, 256) if n <= max(ns)]
    # PREDICT (rule 16).  The sweep is the only term that matters: (n+1) rows
    # of O(n^2) states, 9 nonzeros each, to depth Tp = 3n (mixed) or 8n (same).
    # Rate measured on this loop at n=128/192/256, 1.9e7 state-depths/s.
    sweep = sum((TP_MULT[s]*n)*sum((h + 1)*(n - h + 1) for h in range(n + 1))
                for n in ns for s in ('same', 'mixed'))
    gate = sum(TDEEP[s](n)*sum((h + 1)*(n - h + 1) for h in range(n + 1))
               for n in (32, 48, 64) for s in ('same', 'mixed'))
    psd = sum(4*(n*n//4)**3 for n in (6, 8, 12, 16, 24, 32))*4
    est = sweep/1.9e7 + gate/1.9e7 + psd/1e9 + 2.0*len(LAM)
    print(f'PREDICT: shallow all-h sweeps {sweep:.2g} state-depths, exhaustive '
          f'gate {gate:.2g} state-depths, PSD eigensolves {psd:.2g} flop  ->  '
          f'~{est:.0f} s. Design cap is 120 s per script; pass an n list on '
          f'the command line to split (shared.budget.CAP_SECONDS reads '
          f'{cap.CAP_SECONDS:.0f} and is not the constraint measured against).')
    res = {}
    deadline = cap.hard_cap()
    try:
        print('\n(P) every lumped chain is PSD -- the hypothesis the bound '
              'rests on')
        res['psd'] = stage_psd()
        print('\nlam_1 from the branching route, and the spectral coincidence '
              'as a by-product')
        res['lambda'] = stage_lambda(LAM)
        print('\nthe certificate against the EXHAUSTIVE sweep, at every depth')
        res['gate'] = stage_gate()
        print('\nthe certificate DECLINING, on two cases where it must')
        res['negative_controls'] = stage_negative_controls()
        print('\nwhere it closes, and at what cost')
        res['reach'] = stage_reach(ns)
    finally:
        cap.clear_cap()
        with open(path, 'w') as f:
            json.dump(dict(family='graphs/complete',
                           generated_by='families/graphs/complete/reach.py',
                           unit='survivor sets of query weights h; '
                                'eps_r = max over label PAIRS of '
                                '|K^T(b,a)/pi_b(a) - 1|; eps_a = |w|_1',
                           cost_seconds=round(time.time() - t0, 2),
                           **res), f, indent=1)
    print(f'\nwrote {path}  ({time.time() - t0:.1f} s)')


if __name__ == '__main__':
    main()
