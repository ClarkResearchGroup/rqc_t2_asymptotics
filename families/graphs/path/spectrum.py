#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The spectral module for `graphs/path`: `PATTERN.md` section A (G1, G3) and the
rank step of section 2.4, in one place because two objects are shared.

WHAT LIVES HERE AND WHY IT IS ONE FILE.  Every other notion's amplitude step
needs three things from the spectrum and they are not independent: the
in-class subdominant eigenvalue (G1), which of the levels below it are LIVE at
the label being propagated (2.4 test 2), and the degeneracy tolerance that says
where a rank cut may fall.  Two copies of a tolerance drift, so
`DEGEN_TOL` and `close_multiplet` are defined once, here, and imported.

THE CLOSED FORM.  One same-sign parity block's `2^(n-1)` eigenvalues are exactly
the subset sums

    lambda(S) = 1 - sum_{k in S} e_k ,   S subset {1, ..., n-1},
    e_k       = (1 - 2 c cos(k pi / n)) / (n - 1),    c = q/(q^2 + 1)

-- a free-fermion spectrum over domain walls (`theory_working_notes.tex`
`prop:ff`; the eigenvalue is boxed in `theory.tex` under "Dominant eigenspace").
`stage_closed_form` re-gates it here as a whole-multiset match rather than
inheriting it, because this file is where a consumer would first be hurt by it
being wrong.

THREE STRUCTURAL FACTS ABOUT THIS SPECTRUM, all measured in `stage_*` below and
all consequential:

  (a) THE TWO PARITY BLOCKS ARE EXACTLY ISOSPECTRAL.  So the whole same-sign
      sector has every eigenvalue twice, and the number a notion wants is the
      one taken WITHIN a block (`PATTERN.md` section A G1 -- `A7`).  Within a
      block the top levels are simple, so `r = 1` is legal there as far as
      degeneracy goes.

  (b) EVERY NON-UNIT MIXED LEVEL IS EXACTLY TWO-FOLD, because the mixed
      spectrum is the union of the two blocks' spectra (`prop:mixedparity`) and
      (a) makes that union a doubling.  **In the mixed sector the legal cuts are
      exactly the EVEN ranks.**  `r = 1`, `r = 3`, `r = 5` land strictly inside
      a doublet and break `lem:orbitamp` silently.
      This module is the first to need this: `close_multiplet` is what enforces
      it, and `mixed_levels` returns levels with multiplicities rather than a
      flat list, so a caller cannot index into a multiplet by accident.

  (c) DEEP IN THE SPECTRUM THERE ARE EXACT ACCIDENTAL DEGENERACIES, and they are
      structural: `e_k + e_{n-k} = 2/(n-1)` identically, so `{k, n-k}` and
      `{j, n-j}` are the same level for every `j, k`.  Measured at `n = 6`,
      `q = 2`: the levels ranked 16 and 17 in a parity block differ by
      `1.1e-16`.  This is why `DEGEN_TOL` below carries a RANK CEILING rather
      than being quoted as a property of the family: past the top few levels
      there is no gap for a tolerance to sit under.

WHAT THIS FILE DOES NOT DO.  It does not read an eigenvector.  Amplitudes,
`c_i(a*)` and the stabiliser filter live in `eigenvector.py`, which imports
`close_multiplet` from here.  The split is `PATTERN.md` section A G4's: this
notion reads an eigenVALUE and never evaluates an eigenvector at a label.
"""

import heapq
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
from families.graphs.path import ensemble                          # noqa: E402


#: THE DEGENERACY TOLERANCE FOR THIS FAMILY, AND WHAT IT IS MEASURED AGAINST.
#:
#: The gap below which two levels are ONE eigenspace rather than two.  ABSOLUTE,
#: and the scale it is absolute against is the kernel's spectral radius, which
#: is exactly `1` here (row-stochastic, `lambda_0 = 1` at every `n` and `q`), so
#: it reads the same as a relative tolerance and needs no rescale.
#:
#: SIZED FROM BOTH SIDES, MEASURED ON THIS FAMILY -- and the two sides are
#: `6` and `5` decades away, which is a narrower window than `graphs/cycle`'s
#: `1e-10` sits in.  Do not carry that number here; this one is path's.
#:   * the split `eigh` puts INSIDE a genuine mixed doublet is `<= 1.2e-15`
#:     (mixed sector, complement of the absorbing label, top six doublets,
#:     `n = 6, 8, 10` x `q = 2, 3, 5`), so `1e-9` sits ~6 decades ABOVE the
#:     noise it must not read as a level;
#:   * the smallest GENUINE gap among the top FOUR levels of a parity block is
#:     `1.94e-4` (`n = 8`, `q = 2`, between `1 - e_3` and `1 - e_1 - e_2`), so
#:     `1e-9` sits ~5 decades BELOW the gap it must not read as a degeneracy.
DEGEN_TOL = 1e-9

#: THE RANK CEILING, WHICH IS THE HALF A TOLERANCE ALONE WOULD HIDE (fact (c)).
#: `DEGEN_TOL`'s lower side was sized against the top four levels only.  Among
#: the top SIXTEEN the smallest genuine gap is `1.1e-16` at `n = 6` and
#: `9.2e-6` at `n = 24` -- at or below the noise, so no tolerance separates a
#: level from a degeneracy there.  `close_multiplet` therefore REFUSES above
#: this rank instead of returning a cut it cannot justify.  A refusal is the
#: correct output: this family's spectrum is a continuum and the honest
#: statement is that deep cuts are not decidable in float64, not that they are
#: fine.
MAX_CLOSABLE_RANK = 4


def close_multiplet(w_desc, r, tol_=DEGEN_TOL, ceiling=MAX_CLOSABLE_RANK):
    """ The smallest `r' >= r` whose cut falls BETWEEN two distinct levels.

    `w_desc` is a spectrum in DESCENDING order with the unit eigenvalue at
    index 0, so `r` counts non-unit modes and the cut sits between `w_desc[r]`
    and `w_desc[r+1]`.

    RAISES rather than returning a rank when the multiplet runs off the end of
    the supplied spectrum, or when closing it would need a cut above
    `MAX_CLOSABLE_RANK`.  An unclosable cut is not a smaller problem than a cut
    inside a multiplet: `PATTERN.md` section 0.3, "truncate by clusters, never
    inside one"; every odd-rank cut in the mixed sector is illegal.
    """
    if r < 1:
        raise ValueError(f'rank must be >= 1, got {r}')
    rr = int(r)
    while rr + 1 < len(w_desc) and w_desc[rr] - w_desc[rr + 1] <= tol_:
        rr += 1
    if rr + 1 >= len(w_desc):
        raise AssertionError(f'no closed cut at or below r={r}: the multiplet '
                             f'runs to the end of the supplied spectrum')
    if rr > ceiling:
        raise AssertionError(
            f'closing r={r} needs a cut at r={rr}, above MAX_CLOSABLE_RANK='
            f'{ceiling}. On this family the genuine level spacing below the '
            f'top few is at or under the float64 noise (structural degeneracy '
            f'e_k + e_{{n-k}} = 2/(n-1)), so DEGEN_TOL cannot decide it. '
            f'Refusing rather than guessing.')
    return rr


# ------------------------------------------------------------- the closed form
def levels(n, q):
    """ The `n-1` single-wall levels `e_k`, `k = 1..n-1`, ascending in `k`.

    All strictly positive for every `q >= 2`: `2c = 2q/(q^2+1) <= 4/5 < 1`, so
    `1 - 2c cos(.) > 0`.  That is what makes `S = {}` the top of the block and
    the subset sums below monotone in `S`.
    """
    if n < 2:
        raise ValueError(f'a path needs at least 2 sites, got n={n}')
    c = q/(q*q + 1.0)
    k = np.arange(1, n)
    return (1.0 - 2*c*np.cos(k*np.pi/n))/(n - 1.0)


def block_spectrum_closed_form(n, q):
    """ All `2^(n-1)` eigenvalues of ONE same-sign parity block, descending.

    Both blocks: they are exactly isospectral (fact (a), `stage_isospectral`).
    """
    e = levels(n, q)
    out = []
    for r in range(n):
        for W in itertools.combinations(range(n - 1), r):
            out.append(1.0 - e[list(W)].sum())
    return np.sort(np.array(out))[::-1]


def top_block_levels(n, q, m=8):
    """ The top `m` levels of a parity block as `(lambda, S)`, descending.

    Best-first over subsets, so this is `O(m log m)` and works at ANY `n` --
    `block_spectrum_closed_form` is `2^(n-1)` and stops around `n = 22`.  The
    subset label travels with the eigenvalue because the live/dead verdict of
    `PATTERN.md` 2.4 test 2 is recorded against `S`, not against a rank.
    """
    e = levels(n, q)
    nl = len(e)
    # frontier keyed by (sum, tuple) -- children of S are S + one index above
    # its largest, and S with its largest index promoted by one.  That covers
    # every subset exactly once.
    seen = set()
    heap = [(0.0, ())]
    out = []
    while heap and len(out) < m:
        s, S = heapq.heappop(heap)
        if S in seen:
            continue
        seen.add(S)
        out.append((1.0 - s, S))
        top = S[-1] if S else -1
        if top + 1 < nl:
            child = S + (top + 1,)
            heapq.heappush(heap, (s + e[top + 1], child))
        if S and top + 1 < nl:
            child = S[:-1] + (top + 1,)
            heapq.heappush(heap, (s - e[top] + e[top + 1], child))
    return [(lam, tuple(k + 1 for k in S)) for lam, S in out]


def lambda_1(n, q):
    """ The same-sign SUBDOMINANT eigenvalue, in class (one parity block).

    `PATTERN.md` section 0.6 item 7's indexing: `lambda_0 = 1` is the Haar mode
    and this is `lambda_1`, which a Markov textbook calls `lambda_2`.
    Multiplicity 1 within a block; 2 across the sector, by fact (a).
    """
    return 1.0 - levels(n, q)[0]


def lambda_2(n, q):
    """ The next level down within a block, `S = {2}` -- and it is DEAD at the
    dominant label.  Here for `g_out(1)`, which `PATTERN.md` G3 asks for as a
    companion; never as the truncation competitor.  Use `lambda_live_next`. """
    return 1.0 - levels(n, q)[1]


def lambda_live_next(n, q):
    """ The largest level below `lambda_1` with NON-ZERO amplitude at
    `b* = 10...01`, which is `1 - min(e_3, e_1 + e_2)`.

    MEASURED, not derived: `eigenvector.stage_live_modes` is what establishes
    which of the top levels are live, and it finds the same pattern at every
    `n = 6, 8, 10, 11, 12` and `q = 2, 3` -- `S = {2}` and `S = {1,3}` dead,
    `S = {1}`, `{3}`, `{1,2}`, `{2,3}` live.  VERIFIED RANGE IS THAT GRID; the
    `n = 7`, `q = 2` measurement shows the obvious combinatorial rule extending
    it is false deeper down (working notes, exploratory item 5), so this
    function is a closed form for a measured top-of-band pattern and not for a
    selection rule.

    `n = 4` has no `e_3`: `min` over the available levels is taken there.
    """
    e = levels(n, q)
    cands = [e[0] + e[1]]
    if len(e) >= 3:
        cands.append(e[2])
    return 1.0 - min(cands)


def g_out_1(n, q, live=True):
    """ `1 - lambda_next/lambda_1`.  A COMPANION number only (`PATTERN.md` G3
    item 4): it is a per-layer ratio against a `Theta(1/n)` gap and decays on
    every family in this grid, so it separates nothing.  `D_1` is the
    criterion. """
    nxt = lambda_live_next(n, q) if live else lambda_2(n, q)
    return 1.0 - nxt/lambda_1(n, q)


def D_1(n, q, live=True):
    """ `D(1) = ln(lambda_1/lambda_next) / ln(1/lambda_1)` -- the scale-free
    spacing, on the LIVE modes by default (`PATTERN.md` section 0.3, G3 item 3).

    The LOG form, which is the definition.  The difference form
    `(lambda_1 - lambda_next)/(1 - lambda_1)` is `D_1_difference_form` below and
    the two are interchangeable only as the gap closes; on this family the gap
    IS closing, so they agree to a few percent -- but `stage_spacing` reports
    both so a reader can see that rather than being told it.
    """
    lam = lambda_1(n, q)
    nxt = lambda_live_next(n, q) if live else lambda_2(n, q)
    return float(np.log(lam/nxt)/np.log(1.0/lam))


def D_1_difference_form(n, q, live=True):
    lam = lambda_1(n, q)
    nxt = lambda_live_next(n, q) if live else lambda_2(n, q)
    return float((lam - nxt)/(1.0 - lam))


def mixed_levels(n, q, m=8):
    """ The top `m` DISTINCT mixed levels below the unit one, as
    `(lambda, multiplicity, S)`.

    Returns multiplicities rather than a flat list ON PURPOSE (fact (b)): a flat
    list invites `w[1]` and `w[3]`, which are cuts inside a doublet.  Every
    entry here has multiplicity `2`, so the legal ranks are the even partial
    sums `2, 4, 6, ...`.
    """
    return [(lam, 2, S) for lam, S in top_block_levels(n, q, m + 1)[1:]]


# ------------------------------------------------------- the dense `2^n` gate
def dense_kernel(n, q, sector, gatesets=None):
    """ `K` for one layer via `shared.kernels.apply_layer`, ROW convention:
    `K[b, a]`, row `b` a probability vector (`PATTERN.md` section 0.6 item 1 --
    name every applier for the direction it carries).

    Written out here rather than imported from `phase0.py`: this file gates a
    closed form and the thing it gates against should be readable where it is
    used.  That is duplicated *physics* as a cross-check, which
    `CONVENTIONS.md` section 9 licenses, not duplicated infrastructure.
    """
    gatesets = ensemble.layers(n) if gatesets is None else gatesets
    Nl = 1 << n
    S = np.zeros((2,)*n + (Nl,))
    for b in range(Nl):
        S[tuple((b >> (n - 1 - s)) & 1 for s in range(n)) + (b,)] = 1.0
    S = K.apply_layer(S, gatesets, q, sector)
    return np.ascontiguousarray(S.reshape(Nl, Nl).T)


def parity_index(n, p):
    """ The labels of one same-sign parity block.  `A7`: the same-sign sector's
    two closed classes are the two parity blocks of the Hamming weight. """
    par = np.bitwise_count(np.arange(1 << n, dtype=np.int64)) & 1
    return np.where(par == p)[0]


def mixed_index(n):
    """ The mixed sector's non-absorbing class: every label but the all-ones
    one.  `A7` again, and the recipe is NOT the same-sign one -- the mixed
    sector conserves nothing and has no parity blocks (`PATTERN.md` A G1).
    Applying the parity mask here silently returns `lambda_1 = 1`. """
    return np.arange((1 << n) - 1)


def symmetrise(Kb):
    """ `S_ij = sign(K_ij) sqrt(K_ij K_ji)` -- built FROM THE KERNEL, never
    from `pi` (`PATTERN.md` 2.5).  `sqrt(pi_i/pi_j) K_ij` is the same thing in
    exact arithmetic and multiplies entries by ratios up to `1e38` in floating
    point, destroying exactly the small entries an amplitude is read from. """
    S = np.sign(Kb)*np.sqrt(np.abs(Kb*Kb.T))
    asym = float(np.abs(S - S.T).max())
    if asym > 1e-12:
        raise AssertionError(f'symmetrised kernel is not symmetric: {asym:.2e}')
    return S


def block_spectrum_dense(n, q, sector, p=0):
    """ The in-class spectrum by dense `eigh`, descending.  The gate for the
    closed form, and the only route to the mixed sector's multiplicities. """
    Kd = dense_kernel(n, q, sector)
    idx = parity_index(n, p) if sector == 'same' else mixed_index(n)
    w = np.linalg.eigh(symmetrise(Kd[np.ix_(idx, idx)]))[0]
    return np.sort(w)[::-1]


# ----------------------------------------------------------------- the stages
NS = (4, 5, 6, 7, 8, 9, 10)
QS = (2, 3)


def stage_closed_form(ns=NS, qs=QS, verbose=True):
    """ Gate the closed form against dense `eigh`, as a whole-multiset match,
    per parity block.  Also records the isospectrality of the two blocks. """
    rows = []
    for n in ns:
        for q in qs:
            cf = block_spectrum_closed_form(n, q)
            ws = [block_spectrum_dense(n, q, 'same', p) for p in (0, 1)]
            row = dict(n=n, q=q,
                       multiset_max_abs_diff=float(max(
                           np.abs(w - cf).max() for w in ws)),
                       isospectral_max_abs_diff=float(
                           np.abs(ws[0] - ws[1]).max()),
                       block_dim=int(len(cf)))
            rows.append(row)
            if verbose:
                print(f'  n={n} q={q}: closed form vs eigh '
                      f'{row["multiset_max_abs_diff"]:.2e}, '
                      f'blocks isospectral to '
                      f'{row["isospectral_max_abs_diff"]:.2e}')
    return rows


def stage_mixed_multiplicity(ns=(4, 5, 6, 7, 8, 9, 10), qs=QS, verbose=True):
    """ The multiplet structure, measured here because this module needs it:
    the mixed complement's spectrum is one unit eigenvalue plus exact doublets,
    and it equals the union of the two same-sign blocks minus one unit.

    Reports the max intra-doublet split (must be at the noise) and the min
    inter-doublet gap (must clear `DEGEN_TOL`) over the top six doublets --
    the two sides `DEGEN_TOL` is sized between.
    """
    rows = []
    for n in ns:
        for q in qs:
            w = block_spectrum_dense(n, q, 'mixed')
            nd = min(6, (len(w) - 1)//2 - 1)
            intra = max(abs(w[2*j + 1] - w[2*j + 2]) for j in range(nd))
            inter = min(abs(w[2*j + 2] - w[2*j + 3]) for j in range(nd))
            union = np.sort(np.concatenate(
                [block_spectrum_dense(n, q, 'same', p) for p in (0, 1)]))[::-1]
            rows.append(dict(
                n=n, q=q, doublets_checked=int(nd),
                max_intra_doublet_split=float(intra),
                min_inter_doublet_gap=float(inter),
                union_minus_one_unit_max_diff=float(
                    np.abs(union[1:] - w).max()),
                degen_tol=DEGEN_TOL,
                headroom_above_noise=float(DEGEN_TOL/max(intra, 1e-300)),
                headroom_below_gap=float(inter/DEGEN_TOL)))
            if verbose:
                r = rows[-1]
                print(f'  n={n} q={q}: intra<={intra:.1e} inter>={inter:.1e} '
                      f'union {r["union_minus_one_unit_max_diff"]:.1e} '
                      f'| DEGEN_TOL headroom '
                      f'{r["headroom_above_noise"]:.0e}x above noise, '
                      f'{r["headroom_below_gap"]:.0e}x below gap')
    return rows


def stage_accidental_degeneracy(ns=(6, 8, 10, 12, 16, 24), q=2, verbose=True):
    """ Fact (c), and it is what `MAX_CLOSABLE_RANK` exists for: the smallest
    GENUINE gap among the top `m` levels of a block, as `m` grows.  Also checks
    the identity `e_k + e_{n-k} = 2/(n-1)` that produces the exact ones. """
    rows = []
    for n in ns:
        e = levels(n, q)
        pair = float(np.abs(e[:n - 1] + e[::-1] - 2.0/(n - 1)).max())
        row = dict(n=n, q=q, pairing_identity_residual=pair)
        for m in (2, 4, 8, 16):
            lv = np.array([lam for lam, _ in top_block_levels(n, q, m + 1)])
            row[f'min_gap_top_{m}'] = float((-np.diff(lv)).min())
        rows.append(row)
        if verbose:
            print(f'  n={n}: e_k+e_(n-k)=2/(n-1) to {pair:.1e}; min gap in top '
                  f'2/4/8/16 = ' + ' / '.join(
                      f'{row[f"min_gap_top_{m}"]:.2e}' for m in (2, 4, 8, 16)))
    return rows


def stage_spacing(ns=(4, 6, 8, 10, 12, 16, 24, 32, 48, 64), qs=QS,
                  verbose=True):
    """ `PATTERN.md` section A G3, items 1, 3 and 4 -- item 2 (`c_i(a*)`) is
    `eigenvector.stage_live_modes`, which is where the eigenvector is.

    The restriction is NAMED in every row: same-sign is taken within one parity
    block, mixed within the complement of the absorbing all-ones label.  A
    spacing number without its restriction is not reusable and this notion
    exists to be reused.
    """
    rows = []
    for n in ns:
        for q in qs:
            top = top_block_levels(n, q, 5)
            rows.append(dict(
                n=n, q=q,
                restriction_same='one parity block of |b| (A7)',
                restriction_mixed='complement of the absorbing all-ones label',
                lambda_1=lambda_1(n, q), multiplicity_same_in_block=1,
                multiplicity_same_sector=2, multiplicity_mixed=2,
                lambda_2_raw=lambda_2(n, q), lambda_2_subset=[2],
                lambda_live_next=lambda_live_next(n, q),
                lambda_live_next_subset=(
                    [3] if (len(levels(n, q)) >= 3
                            and levels(n, q)[2] < levels(n, q)[0]
                            + levels(n, q)[1]) else [1, 2]),
                gap=1.0 - lambda_1(n, q),
                g_out_1_live=g_out_1(n, q, True),
                g_out_1_raw=g_out_1(n, q, False),
                D_1_live=D_1(n, q, True),
                D_1_raw=D_1(n, q, False),
                D_1_live_difference_form=D_1_difference_form(n, q, True),
                top_levels=[[float(l), list(S)] for l, S in top]))
            if verbose:
                r = rows[-1]
                print(f'  n={n:>3} q={q}: lam1={r["lambda_1"]:.8f} '
                      f'gap={r["gap"]:.4f} | D(1) live={r["D_1_live"]:.4f} '
                      f'(diff form {r["D_1_live_difference_form"]:.4f}) '
                      f'raw={r["D_1_raw"]:.4f} | g_out live='
                      f'{r["g_out_1_live"]:.4e} raw={r["g_out_1_raw"]:.4e}')
    return rows


def stage_teeth(verbose=True):
    """ `PATTERN.md` section 0.8 item 4 / Phase 0b: show the gates can fail.

    Three corruptions, each aimed at a specific claim this file makes:
      * the WRONG LAYER RULE (`alternating_disjoint` over the same edges) --
        must move the closed-form match;
      * the SAME-SIGN RESTRICTION APPLIED IN THE MIXED SECTOR -- must return a
        second unit eigenvalue, which is `PATTERN.md` A G1's named failure;
      * an ODD-RANK CUT in the mixed sector -- `close_multiplet` must move it.
    """
    out = {}
    n, q = 6, 2
    # 1. wrong layer rule
    alt = [[e for e in ensemble.edges(n) if e[0] % 2 == 0],
           [e for e in ensemble.edges(n) if e[0] % 2 == 1]]
    Kbad = dense_kernel(n, q, 'same', gatesets=alt)
    idx = parity_index(n, 0)
    wbad = np.sort(np.linalg.eigh(symmetrise(Kbad[np.ix_(idx, idx)]))[0])[::-1]
    cf = block_spectrum_closed_form(n, q)
    out['wrong_layer_rule_multiset_diff'] = float(np.abs(wbad - cf).max())
    # 2. same-sign restriction in the mixed sector
    Kd = dense_kernel(n, q, 'mixed')
    ipar = parity_index(n, 0)
    wpar = np.sort(np.linalg.eigvals(Kd[np.ix_(ipar, ipar)]).real)[::-1]
    wright = block_spectrum_dense(n, q, 'mixed')
    out['mixed_with_parity_mask_lambda_1'] = float(wpar[1])
    out['mixed_correct_lambda_1'] = float(wright[1])
    # 3. odd-rank cut
    out['close_multiplet_mixed_r1'] = int(close_multiplet(wright, 1))
    out['close_multiplet_mixed_r3'] = int(close_multiplet(wright, 3))
    try:
        close_multiplet(wright, 5)
        out['close_multiplet_mixed_r5'] = 'DID NOT REFUSE -- BUG'
    except AssertionError as exc:
        out['close_multiplet_mixed_r5'] = f'refused: {exc}'
    if verbose:
        print(f'  wrong layer rule moves the closed-form match by '
              f'{out["wrong_layer_rule_multiset_diff"]:.2e} '
              f'(clean is <1e-14)')
        print(f'  parity mask in the mixed sector returns lambda_1='
              f'{out["mixed_with_parity_mask_lambda_1"]:.6f}, correct is '
              f'{out["mixed_correct_lambda_1"]:.6f}')
        print(f'  close_multiplet: r=1 -> {out["close_multiplet_mixed_r1"]}, '
              f'r=3 -> {out["close_multiplet_mixed_r3"]}, r=5 -> refused')
    return out


def run(verbose=True):
    t0 = time.time()
    rec = dict(family='graphs/path', generated_by=__file__.split('/')[-1],
               code_version=1, notion='spectral_gap_weak/strong',
               interpreter=sys.executable, status='[V]',
               tolerance=1e-13, degen_tol=DEGEN_TOL,
               max_closable_rank=MAX_CLOSABLE_RANK,
               route='closed_form_free_fermion + dense_2n eigh gate')
    if verbose:
        print('closed form vs dense eigh, per parity block:')
    rec['closed_form'] = stage_closed_form(verbose=verbose)
    if verbose:
        print('mixed multiplicity (F76) and the two sides of DEGEN_TOL:')
    rec['mixed_multiplicity'] = stage_mixed_multiplicity(verbose=verbose)
    if verbose:
        print('accidental degeneracy and the rank ceiling:')
    rec['accidental_degeneracy'] = stage_accidental_degeneracy(verbose=verbose)
    if verbose:
        print('G3 spacing report:')
    rec['spacing'] = stage_spacing(verbose=verbose)
    if verbose:
        print('teeth:')
    rec['teeth'] = stage_teeth(verbose=verbose)
    rec['cost_seconds'] = round(time.time() - t0, 3)
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, 'results', 'spectrum.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(rec, fh, indent=1, sort_keys=True)
    if verbose:
        print(f'wrote {path}  ({rec["cost_seconds"]} s)')
    return rec


if __name__ == '__main__':
    run()
