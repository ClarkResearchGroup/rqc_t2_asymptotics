#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Depth curves off the matrix-product route, and the paper's closed form checked
against them.  **STAGING LOCATION**, same argument as `curves.py`: both cells
need it and both cells are one owner's.

`families/brickwork/tn.py` is the engine; this file is what a caller runs.  It
does four things and they are deliberately separate:

  1. `diagonal_curve` -- the exact `eps_diag(b, T)` curve for ONE label, at any
     `n` the engine reaches.  **This is the paper's brickwork experiment**: its
     50-qubit figure is one fixed label evolved, not a max over `2^n` of them
     (`_agents/archivist/brickwork-upstream-2026-08-30.md` section 2).
  2. `max_over_wall_classes` -- the max over a REPRESENTATIVE SET, for the
     sizes where the leader claim can still be tested rather than assumed.
  3. `paper_model` -- `f(n, q, eps) = alpha (ln n - ln eps) + beta` with the
     closed forms from `theory/sources/belkin_2designs.tex`
     eq. `brickwork_alpha` / `brickwork_beta`.  The open cell's
     `theory_working_notes.tex` asks, among its open questions, whether *"the
     paper's semi-empirical f ... has [been] checked against this data"*; this
     is the function that checks it.
  4. `rtol_agreement` -- the accuracy statement at sizes with no dense
     reference.  A truncated route that reports a number without reporting how
     it moves when the truncation is tightened has not said what it knows.

DEPTHS ARE IN LAYERS EVERYWHERE, as in `curves.py`.  `PATTERN.md` section 0.7's
gates-per-layer factor is `(n-1)/2` open and `n/2` periodic and is applied by
the caller.

WHAT THE NUMBER IS, STATED ONCE.  `eps_diag(b, T) = K^T(b,b)/K_Haar(b,b) - 1`.
It is **exact** (up to the reported truncation), it is a **lower bound** on
`relative_weak`, and it equals `relative_weak` under two claims that are `[V]`
and not proved: the diagonal collapse (`max_{b,a} = max_b diag`, verified
`n = 4..12` in both cells) and the cell's dominant-label claim.  Every record
this module writes carries `notion: 'eps_diag'` and not `'relative_weak'`, and
the two claims are named in the record rather than in a comment.
"""

import math
import time

import numpy as np

from shared import kernels as K
from shared import notions as N
from shared import budget as cap
from families.brickwork import tn
from families.brickwork import curves as C
from families.brickwork import cycle_driver as drv


Q = 2

#: Targets a depth-to-reach is quoted at.  Three more decades than `curves.py`
#: asks for, because the whole point of the deviation gauge is that the deep
#: tail is now available: `curves.EPS_TARGETS` stops at `1e-3` and its
#: `EPS_STOP` at `1e-5` precisely because the `2^n` route's roundoff floor is
#: near there.  This route's floor is set by `rtol`, not by `2^n eps_mach`.
EPS_TARGETS = (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6)

#: Stop two decades below the smallest target, same rule as `curves.EPS_STOP`.
EPS_STOP = 1e-8

#: A depth sweep that has not crossed `EPS_STOP` by here is reported truncated
#: rather than run further.  `T ~ alpha ln n` with `alpha ~ 4.5` at `q = 2`, so
#: 200 layers covers `n` past `10^6` at `eps = 1e-6`.
DEPTH_CAP = 200


# ------------------------------------------------------------- the curves
def diagonal_curve(ens, n, b, q=Q, sector='same', trunc=None,
                   eps_stop=EPS_STOP, depth_cap=DEPTH_CAP, deadline=None):
    """ `eps_diag(b, T) = K^T(b,b)/K_Haar(b,b) - 1`, layer by layer.

    Returns `(rows, meta)`.  Each row carries the depth, the value, the bond the
    state reached, and the reprojection leak MEASURED AGAINST THE SIGNAL -- see
    below, it is the field that says whether the answer at that depth is
    physics.

    THE LEAK FIELD, because a truncation diagnostic that is not scaled to the
    signal is not a diagnostic.  `tn.reproject` returns the stationary mass a
    truncation injected.  What matters is that mass's contribution to the
    readout, `leak * pi(b)`, against the readout itself, `d(b)`.  That RATIO is
    `leak_over_signal` here, and when it approaches 1 the value at that depth is
    the truncation error rather than the deviation.  It is recorded at every
    depth, not asserted on, so a curve's usable range is read off the data.
    """
    trunc = trunc or tn.Truncation()
    cyc = ens.layers(n)
    modes = tn.closed_class_modes(n, q, sector)
    piv = tn.LabelMPS.haar_row(n, q, sector, b)
    _, log_pib = piv.amplitude_log(b)
    state = tn.deviation_state(n, q, sector, b).canonicalise(0)
    rows = []
    t0 = time.time()
    for T in range(1, depth_cap + 1):
        tn.apply_cycle(state, cyc, q, sector, 1, t0=(T - 1) % len(cyc),
                       trunc=trunc, modes=None)
        # Reproject FIRST, then read: the reported value is the clean one and
        # `leak_over_signal` is the size of the correction that produced it,
        # measured against that same clean value.  Reading before reprojecting
        # would report a number containing the very error being measured.
        state, leak = tn.reproject(state, modes, trunc)
        sign, log_amp = state.amplitude_log(b)
        eps = sign*math.exp(log_amp - log_pib)
        # `leak` comes back RELATIVE to ||d||_2, so restore the scale before
        # comparing it to the readout: the stationary mass `s` contributes
        # `s * pi(b)` to `d(b)`, and it is that against `d(b)` that says
        # whether the value at this depth is physics.
        over = (max(abs(x) for x in leak)
                * math.exp(state.log_norm + log_pib - log_amp)
                if log_amp > -math.inf else None)
        # THE TRUNCATION AMPLIFICATION, computed rather than assumed.  A
        # truncation bounds the error in the 2-NORM of the whole state; the
        # readout is ONE amplitude.  So the relative error in `eps` is `rtol`
        # times `||d||_2 / |d(b)|`, and that ratio GROWS EXPONENTIALLY IN n --
        # the mass of `d` sits at labels of typical Hamming weight while `b` is
        # a weight-2 label.  The state is kept at unit 2-norm (the scale rides
        # in `log_norm`), so the ratio is exactly `exp(log_norm - log|d(b)|)`
        # and costs nothing to report.  `rtol * amplification` is then a
        # conservative per-step error bar on `eps`: measured against the
        # rtol-convergence stage it is about 100x pessimistic, which is the
        # right direction for a bar.
        amp = (math.exp(state.log_norm - log_amp)
               if log_amp > -math.inf else None)
        rows.append(dict(T=T, eps=float(eps), bond=int(state.bond),
                         leak_over_signal=(float(over) if over is not None
                                           else None),
                         amplification=(float(amp) if amp is not None
                                        else None),
                         err_bar=(float(amp*trunc.rtol) if amp is not None
                                  else None)))
        if abs(eps) < eps_stop:
            break
        if deadline is not None and cap.remaining(deadline) < 15.0:
            rows[-1]['truncated_by_budget'] = True
            break
    meta = dict(n=n, q=q, sector=sector, label=int(b),
                label_bits=format(int(b), '0%db' % n),
                wall_class=list(C.wall_class(n, int(b))),
                depths=len(rows), cost_seconds=round(time.time() - t0, 3),
                truncation=trunc.record(),
                notion='eps_diag',
                notion_note=(
                    'K^T(b,b)/K_Haar(b,b) - 1 for ONE label. Exact to the '
                    'reported truncation; a LOWER BOUND on relative_weak. It '
                    'equals relative_weak only under (i) the diagonal '
                    'collapse, [V] at n=4..12 in both cells, and (ii) this '
                    "cell's dominant-label claim. Neither is proved."),
                depth_unit='layers')
    return rows, meta


def depth_to_reach(rows, eps, subsequence=None):
    """ `curves.depth_to_reach` on this module's row shape.

    Delegated rather than re-implemented: the sawtooth argument, the
    `subsequence` parity and the log-linear interpolation are the same facts
    about the same family, and two copies of them would drift.
    """
    return C.depth_to_reach(rows, eps, key='eps', subsequence=subsequence)


def reach_record(rows, eps_targets=EPS_TARGETS):
    """ Depth-to-reach at every target, straight and same-parity.

    Both are reported for the reason `curves.depth_to_reach` gives: the open
    cell's two half-layers have different gate counts, so the exact curve is a
    two-phase geometric and a straight interpolation across a parity boundary
    is biased by up to half the sawtooth. Differencing them shows the size of
    the bias instead of assuming it small.
    """
    out = {}
    for e in eps_targets:
        t = depth_to_reach(rows, e)
        te = depth_to_reach(rows, e, subsequence='even')
        to = depth_to_reach(rows, e, subsequence='odd')
        out[f'T_{e:g}'] = t
        out[f'T_{e:g}_even_only'] = te
        out[f'T_{e:g}_odd_only'] = to
        out[f'sawtooth_{e:g}'] = (
            float(te - t) if (t is not None and te is not None) else None)
    return out


# ------------------------------------------------- the max over labels
def all_labels(n, sector='same'):
    """ Every query row a max over labels ranges over.

    `shared.kernels.valid_rows`, as a list -- so the mixed sector's all-ones
    identity-Pauli row is already dropped and `deviation_state` never sees the
    label it refuses.
    """
    return [int(b) for b in K.valid_rows(n, sector)]


#: The per-bond invariant a covering layer leaves behind, PER SECTOR.  These are
#: two different functions of the pair and that is the whole content of this
#: constant existing:
#:
#:   same    `b_i XOR b_j` -- `edge_kernel`'s rows `00` and `11` are identical
#:           and so are `01` and `10`, so the gate keeps only the pair's wall.
#:   mixed   `b_i AND b_j` -- rows `00`, `01`, `10` are ALL identical and row
#:           `11` is absorbing (the identity Pauli), so the gate keeps only
#:           whether the pair was `11`.
#:
#: Both give `2^(n/2)` classes on a covering layer, measured at `0.0e+00` row
#: spread.  Using the same-sign invariant in the mixed sector gives a row spread
#: of `1.00e+00` -- it is not a near miss, and it is the reason this is a table
#: rather than one expression with a comment.
BOND_INVARIANT = {'same': lambda bi, bj: bi ^ bj,
                  'mixed': lambda bi, bj: bi & bj}


def label_class(n, b, sector='same', periodic=False):
    """ The complete invariant of a query row: **what makes two labels the same
    experiment.**

    `(per-bond invariant on the even bonds, bits of any site the even layer does
    not cover)`.  For `T >= 1` the whole ROW `K^T(b, .)` depends on `b` through
    this and nothing else, EXACTLY -- measured
    `|K^T(b,.) - K^T(b',.)|_max = 0.0e+00` for every pair in a class, both
    sectors, `n = 6..11`, `T = 1..12`, both cells.

    The invariant is SECTOR-DEPENDENT -- see `BOND_INVARIANT`.  A covering layer
    of Haar gates forgets everything about its pair except the one function of
    it the gate's rows do not distinguish, and that function is the pair XOR in
    the same-sign sector and the pair AND in the mixed one.

    **Class counts -- the answer to "how many distinct experiments are there":**

        open, n even     2^(n/2)
        open, n odd      2^((n+1)/2)      -- site n-1 is idle in the even layer
        periodic         2^(n/2)          -- every layer covers

    Measured exactly at `0.0e+00` in both sectors.  Taking the wall pattern
    alone at odd `n` is wrong and not subtly so: the row spread is then
    `1.2e-1 .. 7.3e-1`.
    """
    f = BOND_INVARIANT[sector]
    walls, covered = [], set()
    for i in range(0, n - 1, 2):
        bi = (b >> (n - 1 - i)) & 1
        bj = (b >> (n - 1 - (i + 1))) & 1
        walls.append(f(bi, bj))
        covered.update((i, i + 1))
    if periodic:
        covered = set(range(n))
    idle = tuple((b >> (n - 1 - i)) & 1 for i in range(n) if i not in covered)
    return tuple(walls), idle


def class_representatives(n, sector='same', periodic=False):
    """ One label per `label_class` -- `2^ceil(n/2)` open, `2^(n/2)` ring.

    **A COMPLETE set for the relative error, and NOT for the diagonal proxy.
    An earlier version of this docstring said the opposite and the correction is
    the point of it.**

    True: the ROW FUNCTIONAL `max_a |K^T(b,a)/H(b,a) - 1|` -- `relative_weak`'s
    per-row quantity, the actual notion -- and the row TVD are **exactly**
    constant on a class, measured `0.0e+00` relative spread.  So

        relative_weak, additive_weak  =  max over 2^ceil(n/2) CLASSES.

    Also true: `eps_diag(b) = K^T(b,b)/H(b,b) - 1` is **not** class-constant,
    relative spread `~1.0`.  Not a contradiction -- `eps_diag` ties the column to
    the row, and while every member of a class shares the row, each picks a
    *different column out of it*.  **Reading the second fact as refuting the
    first was the mistake.**

    The representative per bond: same-sign `00` for invariant 0 and `01` for 1;
    mixed `00` for 0 and `11` for 1.  At odd `n` on the open chain the idle
    trailing site takes BOTH values, because it is part of the invariant --
    emitting only `0` there covers half the classes and silently understates any
    max over it, which is what this function did until 2026-08-30.
    """
    m = n//2
    pair = {'same': ((0, 0), (0, 1)), 'mixed': ((0, 0), (1, 1))}[sector]
    idle_bits = [0] if (periodic or n % 2 == 0) else [0, 1]
    out = []
    for w in range(1 << m):
        base = 0
        for k in range(m):
            hi, lo = pair[(w >> (m - 1 - k)) & 1]
            base = (base << 1) | hi
            base = (base << 1) | lo
        for t in idle_bits:
            out.append((base << 1) | t if n % 2 else base)
    return sorted(set(out))


#: Back-compatible alias.  `wall_class` is the same-sign name and the same-sign
#: name only; the mixed invariant is not a wall.
def wall_class_representatives(n, parity=None, periodic=False):
    reps = class_representatives(n, 'same', periodic=periodic)
    if parity is None:
        return reps
    return [b for b in reps if (bin(b).count('1') & 1) == parity]


#: The most classes a competitor set will enumerate exhaustively.  Above this
#: the set is built from LOW-WALL-NUMBER classes only -- see `competitor_labels`.
MAX_ENUMERATED_CLASSES = 4096

#: Hard ceiling on a competitor set.  A "competitor set" that is exponential in
#: `n` is not a competitor set, it is an exhaustive max wearing the wrong name,
#: and the caller's budget will find out before the docstring does.
MAX_COMPETITORS = 8192


def competitor_labels(n, ens=None, max_walls=2):
    """ A named, BOUNDED competitor set for the large-`n` lower bound on the max.

    An exhaustive max needs `2^n` runs (`max_over_labels`) and this route has it
    only to `n ~ 12`.  Above that the reported max is a LOWER BOUND over a set
    that is written down rather than assumed, which is the honest version of the
    same statement.

    **This function shipped once with a `2^(n/2)` term in it and hung at
    `n = 64`**, which is the exact defect its own docstring was warning about one
    paragraph up: it included one representative per even-bond wall class, and
    there are `2^floor(n/2)` of those.  A set advertised as the affordable
    alternative to `2^n` must not be exponential in `n`; it now is not, and
    `MAX_COMPETITORS` refuses rather than hangs if that is ever reintroduced.

    The set, and why each part is in it:

    * the cell's own claimed leader, and **the other cell's** -- `[1 0 ... 0 1]`
      and all-zeros -- so each cell is always run against the label that beats it
      on the other boundary condition;
    * every weight-1 and weight-2 label: `O(n^2)`, and it is where both cells'
      leaders live and where the slow modes localise;
    * the all-ones and alternating labels, because the ALTERNATING label is the
      measured argmax at `T = 1` (`_tn_driver.CLAIM_MIN_T`), so it is the one
      label known to beat the claimed leader somewhere;
    * wall classes with at most `max_walls` antisymmetric even bonds, which is
      the low-wall sector both leaders sit in -- `O(n^max_walls)`, not
      `2^(n/2)`.  Below `MAX_ENUMERATED_CLASSES` classes the enumeration is
      exhaustive instead, since it is then cheaper than the weight-2 part.

    **Declared reach: `n <= ~110` at `max_walls = 2`**, where the weight-2 part
    alone (`n(n-1)/2`) reaches the ceiling; past that it RAISES rather than
    quietly returning a subset, per `CONVENTIONS.md` section 6's "validity is a
    code state".  **Cost, so nobody discovers it by waiting:** the set is
    `O(n^2)` curves, so at `n = 32` it is ~530 curves and a few minutes, and at
    `n = 64` it is ~2100 curves and well over an hour.  It is affordable at the
    bottom of the range this route reaches and not at the top -- it does NOT
    follow the single-label route to `n = 256`.

    It is a lower bound and the record says so.  What it is NOT is a
    substitute for `max_over_labels`, and no caller should read it as one.
    """
    m = n//2
    out = {0, C.entangled_boundaries(n), (1 << n) - 1}
    out.add(int('01'*(n//2) + '0'*(n % 2), 2))
    out.add(int('10'*(n//2) + '1'*(n % 2), 2))
    if ens is not None and hasattr(ens, 'dominant_label'):
        out.add(int(ens.dominant_label(n)))
    for i in range(n):
        out.add(1 << i)
        for j in range(i + 1, n):
            out.add((1 << i) | (1 << j))
    if (1 << m) <= MAX_ENUMERATED_CLASSES:
        walls = range(1 << m)
    else:
        walls = [0]
        for k in range(1, max_walls + 1):
            for combo in _combinations(range(m), k):
                w = 0
                for c in combo:
                    w |= 1 << (m - 1 - c)
                walls.append(w)
    for w in walls:
        b = 0
        for k in range(m):
            b = (b << 1) | 0
            b = (b << 1) | ((w >> (m - 1 - k)) & 1)
        if n % 2:
            b <<= 1
        out.add(b)
    if len(out) > MAX_COMPETITORS:
        raise ValueError(
            f'competitor set for n={n} is {len(out)} labels, over the '
            f'{MAX_COMPETITORS} ceiling. A competitor set that grows like this '
            f'is an exhaustive max under the wrong name -- lower max_walls, or '
            f'call max_over_labels and accept its reach.')
    return sorted(out)


def _combinations(seq, k):
    from itertools import combinations
    return combinations(seq, k)


def max_over_labels(ens, n, q=Q, sector='same', trunc=None,
                    eps_stop=EPS_STOP, depth_cap=DEPTH_CAP,
                    labels=None, depth=None, deadline=None):
    """ `max_b |eps_diag(b, T)|` over a label set, depth by depth.

    `labels=None` means EVERY label (`all_labels`), i.e. a genuine max; any
    other set makes the result a lower bound and the caller says which.

    **Every label is run to the SAME depth, and that is not an efficiency
    detail.**  The obvious design -- run each label until its own curve drops
    below `eps_stop`, then combine -- is what the source repo does
    (`scripts/s08_19_brickwork_t2_plots.exact_timeseries_max`) and it has two
    failure modes here that the fixed depth simply does not have:

      * a curve that passes through ZERO retires at its transient crossing and
        is then padded with that zero for ever, although its `|eps|` grows
        again afterwards.  `eps_diag` is signed and does cross zero for many
        labels, so this is not hypothetical;
      * the combined max stops being exact at the first depth where the winner
        has been retired, so the rule needs a truncation test on top, and a
        missing one turns a max silently into a lower bound.

    The depth is taken from the cell's own claimed leader unless given.  The
    max is over `|eps|` -- the notion is `max |K/H - 1|`, so a large NEGATIVE
    deviation counts, and a signed max would miss it.
    """
    trunc = trunc or tn.Truncation()
    exhaustive = labels is None
    labels = [int(x) for x in (labels if labels is not None
                               else all_labels(n, sector))]
    if depth is None:
        lead, _ = diagonal_curve(ens, n, int(ens.dominant_label(n)), q, sector,
                                 trunc=trunc, eps_stop=eps_stop,
                                 depth_cap=depth_cap)
        depth = len(lead)
    series, meta, ran = [], [], []
    for b in labels:
        rows, _ = diagonal_curve(ens, n, b, q, sector, trunc=trunc,
                                 eps_stop=0.0, depth_cap=depth,
                                 deadline=deadline)
        series.append([r['eps'] for r in rows])
        ran.append(b)
        meta.append(dict(label=b, eps_at_last_depth=rows[-1]['eps']))
        if deadline is not None and cap.remaining(deadline) < 15.0:
            break
    if not series:
        return [], dict(n=n, q=q, sector=sector, labels=0, depth=0,
                        exhaustive=False, per_label=[],
                        note='no label completed inside the budget')
    # Truncate to the depths where EVERY tracked label has a value, rather than
    # padding a short curve with its last entry.  Padding is how a max quietly
    # becomes wrong rather than merely incomplete: the max is over `|eps|`, so
    # a curve frozen at its last magnitude can out-rank a live one that kept
    # decaying.  Only a budget cut can shorten a curve here, and when one does
    # the honest answer is fewer depths, not more labels than were run.
    L = min(len(x) for x in series)
    A = np.array([x[:L] for x in series])
    out = []
    for t in range(A.shape[1]):
        col = np.abs(A[:, t])
        i = int(np.argmax(col))
        out.append(dict(T=t + 1, eps=float(col[i]), signed=float(A[i, t]),
                        arg=int(ran[i]),
                        ties=int(np.count_nonzero(
                            col >= col[i]*(1 - 1e-12)))))
    return out, dict(
        n=n, q=q, sector=sector, labels=len(ran), depth=int(A.shape[1]),
        depth_requested=int(depth),
        exhaustive=bool(exhaustive and len(ran) == len(labels)),
        per_label=meta,
        note=('a max over EVERY label, at a common depth' if exhaustive else
              'a LOWER BOUND: the max over a named competitor set, not over '
              'all 2^n labels'))


def max_over_classes(ens, n, q=Q, sector='same', trunc=None, depth=None,
                    eps_stop=EPS_STOP, depth_cap=DEPTH_CAP, deadline=None):
    """ **`relative_weak` and `additive_weak` EXACTLY, from `2^(n/2)`
    propagations instead of `2^n`.**

    For `T >= 1` the row `K^T(b, .)` is a function of
    `label_class(n, b, sector)` alone (`0.0e+00`, measured, both sectors), so
    every ROW functional is a class function and one representative per class
    gives the max over every label.

    **Even `n` only, by decision.**  At odd `n` on the open chain the class
    carries the idle site's bit as well; `label_class` and
    `class_representatives` handle that, but this route refuses odd `n` rather
    than carry an unexercised branch.

    Four things come out per depth and only the first costs anything:

    `relative`
        `max_a |delta(a)|/H(a)` over the reference's support, maximised over
        classes.  **Exact** -- the notion, not the diagonal proxy
        `diagonal_curve` returns.  Needs the state densely, hence the `n = 24`
        cap `LabelMPS.to_dense` imposes.
    `additive`
        `2 max_b sum_a (K - H)^+`, in the positive-part form
        `shared.notions.row_functionals` insists on -- a sum of non-negative
        terms, which cannot cancel.  Also exactly a class function.
    `diagonal_max` and `collapse_rel_gap`
        `max_b |K^T(b,b)/H(b,b) - 1|` over ALL `2^n` labels, because once the
        state is dense every member of the class is a lookup.  So the diagonal
        collapse -- `[V]` only to `n = 12` before this, and one of the two
        unproved claims the single-label route rests on -- is CHECKED wherever
        this runs, for free.
    `anticoncentration`
        the diagonal at `b = 0`, which is its own class's representative.

    In the mixed sector the all-ones class is exactly `{all-ones}`, the identity
    Pauli, which `shared.kernels.valid_rows` excludes and `tn.deviation_state`
    refuses.  It is skipped and contributes 0 -- the same treatment
    `shared.notions.notions_at_depth` gives it.

    **Cost, measured** (`q=2`, `rtol=1e-11`, curve to `eps = 1e-8`): 2.5 s at
    `n=10`, 6.8 s at 12, 18.5 s at 14, **57.9 s open / 60.5 s ring at 16** --
    both inside the 120 s cap; about `2.7x` per step of two.  Extrapolated,
    NOT measured: `n=18` ~2.5 min, `n=20` ~7 min, `n=24` ~50 min.
    """
    if n % 2:
        raise ValueError(
            f'n={n} is odd. This route is even-n only by decision: at odd n on '
            f'the open chain a label class carries the idle site n-1 bit too '
            f'(2^((n+1)/2) classes, not 2^(n/2)). label_class and '
            f'class_representatives handle it; this route does not.')
    if n > 24:
        raise ValueError(
            f'n={n} needs a dense 2^n state per class to take max_a; '
            f'LabelMPS.to_dense caps at 24 and so does this. The single-label '
            f'route reaches 256 and this one does not -- different questions.')
    trunc = trunc or tn.Truncation()
    cyc = ens.layers(n)
    periodic = len(cyc) == 2 and len(cyc[1][0]) == n//2
    reps = class_representatives(n, sector, periodic=periodic)
    modes = tn.closed_class_modes(n, q, sector)
    if depth is None:
        lead, _ = diagonal_curve(ens, n, int(ens.dominant_label(n)), q, sector,
                                 trunc=trunc, eps_stop=eps_stop,
                                 depth_cap=depth_cap)
        depth = len(lead)

    members = {}
    for bb in range(1 << n):
        members.setdefault(label_class(n, bb, sector, periodic), []).append(bb)

    best = {k: np.full(depth, -np.inf) for k in ('rel', 'add', 'dia')}
    arg = {k: np.zeros(depth, np.int64) for k in ('rel', 'add', 'dia')}
    anti = np.zeros(depth)
    ran, skipped = 0, []
    for rep in reps:
        try:
            state = tn.deviation_state(n, q, sector, rep).canonicalise(0)
        except ValueError:
            skipped.append(int(rep))          # the identity-Pauli class
            continue
        h = K.haar_row(n, q, sector, rep)
        sup = h > 0
        hs = np.where(sup, h, 1.0)
        mem = np.array(members[label_class(n, rep, sector, periodic)])
        for t in range(depth):
            tn.apply_cycle(state, cyc, q, sector, 1, t0=t % len(cyc),
                           trunc=trunc, modes=None)
            state, _ = tn.reproject(state, modes, trunc)
            d = state.to_dense()
            v = float(np.abs(np.where(sup, d/hs, 0.0)).max())
            if v > best['rel'][t]:
                best['rel'][t], arg['rel'][t] = v, rep
            av = 2.0*float(np.maximum(d, 0.0).sum())
            if av > best['add'][t]:
                best['add'][t], arg['add'][t] = av, rep
            dv = np.abs(d[mem]/h[mem])
            i = int(np.argmax(dv))
            if dv[i] > best['dia'][t]:
                best['dia'][t], arg['dia'][t] = float(dv[i]), int(mem[i])
            if rep == 0:
                anti[t] = float(d[0]/h[0])
        ran += 1
        if deadline is not None and cap.remaining(deadline) < 20.0:
            break

    rows = [dict(T=t + 1,
                 relative=float(best['rel'][t]),
                 arg_relative=int(arg['rel'][t]),
                 additive=float(best['add'][t]),
                 arg_additive=int(arg['add'][t]),
                 diagonal_max=float(best['dia'][t]),
                 arg_diagonal=int(arg['dia'][t]),
                 anticoncentration=float(anti[t]),
                 collapse_rel_gap=float(
                     abs(best['rel'][t] - best['dia'][t])
                     / max(best['rel'][t], 1e-300)))
            for t in range(depth)]
    return rows, dict(
        n=n, q=q, sector=sector, depth=int(depth), classes=len(reps),
        classes_run=ran, skipped_identity_pauli=skipped,
        exhaustive=bool(ran + len(skipped) == len(reps)),
        route='tn_all_classes', depth_unit='layers',
        truncation=trunc.record(),
        note=('EXACT max over every label via the 2^(n/2) label-class '
              'reduction -- the notions, not the diagonal proxy. '
              'collapse_rel_gap CHECKS the diagonal collapse rather than '
              'assuming it.'))


def notions_over_classes(ens, n, q=Q, trunc=None, eps_stop=EPS_STOP,
                         depth_cap=DEPTH_CAP, deadline=None):
    """ The weak notions exactly, and the strong ones **at odd depth only**.

    Both sectors through `max_over_classes`, then assembled the way
    `shared.notions.notions_at_depth` assembles them -- including its licence
    discipline, which for this family is the whole difficulty:

    **`A1` (transposition invariance) is measured FALSE at even brickwork
    depth**, and `A1` is what collapses the sixteen orientation words onto these
    two sectors.  So a max over sectors is a supremum at ODD depth and is not
    one at even depth, and the four strong notions are **withheld** at even
    depth rather than returned wrong -- the error under-reports, i.e. it points
    toward certifying a design that has not been certified.  `ens.a1_holds(T)`
    is the predicate and it has no default.

    The periodic cell's `strong_notions_rescued_by_shift` says a max-over-labels
    functional is unaffected there even at even depth.  It is recorded as a
    separate field rather than used to relax the licence, because it is a
    property of the FUNCTIONAL and the licence is a property of the ensemble --
    conflating the two is what that predicate exists to prevent.

    `measurable_* = additive_*` is the k=2 identity and goes through
    `shared.notions._measurable_from_additive`, so there is one place to change
    when a third moment arrives rather than two copies of an expression.
    """
    out = {}
    for sector in K.SECTORS:
        out[sector] = max_over_classes(ens, n, q, sector, trunc=trunc,
                                       eps_stop=eps_stop, depth_cap=depth_cap,
                                       deadline=deadline)
    same, mixed = out['same'][0], out['mixed'][0]
    depth = min(len(same), len(mixed))
    rescued = getattr(ens, 'strong_notions_rescued_by_shift', None)
    recs = []
    for t in range(depth):
        s_, m_ = same[t], mixed[t]
        T = t + 1
        r = dict(T=T,
                 anticoncentration=s_['anticoncentration'],
                 relative_weak=s_['relative'],
                 additive_weak=s_['additive'],
                 measurable_weak=N._measurable_from_additive(s_['additive']),
                 arg_relative_weak=s_['arg_relative'],
                 arg_additive_weak=s_['arg_additive'],
                 diagonal_collapse_rel_gap=s_['collapse_rel_gap'],
                 a1_holds=bool(ens.a1_holds(T)))
        if ens.a1_holds(T):
            r['relative_strong'] = max(s_['relative'], m_['relative'])
            r['additive_strong'] = max(s_['additive'], m_['additive'])
            r['measurable_strong'] = N._measurable_from_additive(
                r['additive_strong'])
            r['strong_sector_relative'] = (
                'mixed' if m_['relative'] > s_['relative'] else 'same')
        else:
            r['strong_notions_withheld'] = (
                'A1 is false at even brickwork depth, so a max over these two '
                'sectors is not a supremum. Withheld rather than returned '
                'wrong; the error under-reports.')
        if rescued is not None:
            r['strong_rescued_by_shift'] = bool(rescued(T))
        recs.append(r)
    return recs, {k: v[1] for k, v in out.items()}


# -------------------------------------------------------- the paper's model
def periodic_band(n, q=Q):
    """ **The periodic cell's closed form: the WHOLE curve, not just a depth.**

    Returns `[(lambda_k, C_k), ...]` over the contributing modes, so that

        eps_anti(T)  =  sum_k C_k lambda_k^{T/2}          (T layers, T even)

        lambda_k = [ (2q/(q^2+1)) cos(k pi / n) ]^4
        C_k      = (q^2-1)^2 / ( 4 q^2 sin^2(k pi / n) )

    over **odd** `k` with `1 <= k < n/2`.  Even `k` and every multi-wall product
    have amplitude zero (measured at `1e-30`).  `lambda_k = lambda_{n-k}`, so
    `C_k` is the TOTAL coefficient of that eigenvalue -- the `k` and `n-k` modes
    are one term, and splitting them is how a first attempt at this got a factor
    of exactly 2 wrong at every `n`.

    HOW EACH HALF IS KNOWN, because they are known differently:

    `lambda_k`  **[D]**, derived.  The open chain's one-switch block is a
        tridiagonal Toeplitz matrix with eigenvalues `c^2(2 + 2cos(2k pi/n))`,
        `c = q/(q^2+1)`, which is `[(p-r)cos(k pi/n)]^2`; and Deneris' Theorem 1
        gives the closed-boundary block as its exact SQUARE.  Checked against
        this repository's own `predicted_period_lam1` to `2e-16`.
    `C_k`  **[V]**, verified, NOT derived.  Found by inspection of the exact
        amplitudes and then checked: `A_1` against the closed form to
        `1e-9 .. 1e-7` at `q = 2, 3` and `n = 6 .. 40`; `A_3/A_1` against
        `sin^2(pi/n)/sin^2(3 pi/n)` to five digits at `n = 20`; and the whole
        curve reconstructed to `5e-7` above the handover depth.  **The
        derivation from Deneris' eigenvector is not done.**

    Two structural remarks that are free and worth keeping:

    * `C_k = [ (q - 1/q) / (2 sin(k pi/n)) ]^2` is a **perfect square**, which is
      what an amplitude `l_k(0) r_k(0)/pi(0)` should be and is a hint about where
      the derivation goes.
    * **the `q`-dependence is a pure multiplicative factor**, `(q^2-1)^2/q^2`,
      independent of `n` and of `k`.  Measured: the ratio of the `q=3` to the
      `q=2` amplitude is `256/81` at every `n` from 6 to 40.

    The amplitude was obtained from a spectral expansion that needed correcting
    once: the period operator is **not** reversible -- `A6` needs a palindromic
    word and a period is even-length -- so the pi-orthonormal form
    `psi_k(0)^2` is wrong and the biorthogonal `l_k(0) r_k(0)/pi(0)` is right.
    The symmetry residual caught it immediately (`0.1`, not `1e-16`).
    """
    if n % 2 or n < 4:
        raise ValueError(f'periodic brickwork needs an even n >= 4, got {n}')
    p, r = K.gate_weights(q)
    pr = p - r
    out = []
    for k in range(1, (n + 1)//2, 2):
        c, sn = math.cos(k*math.pi/n), math.sin(k*math.pi/n)
        out.append(((pr*c)**4, (q*q - 1.0)**2/(4.0*q*q*sn*sn)))
    return out


def periodic_curve(n, q=Q, T=None):
    """ `eps_anti(T)` from `periodic_band`.  `T` in LAYERS and even. """
    return sum(C*lam**(T/2.0) for lam, C in periodic_band(n, q))


def periodic_depth(n, q=Q, eps=1e-2, mode='full'):
    """ The `eps`-design depth in LAYERS for the periodic cell.

    `full`
        invert the band sum numerically.  **Residual against measurement:
        `|T - f| <= 0.0009` layers over `n = 6..40`, `q = 2, 3`,
        `eps = 1e-2 .. 1e-6`** -- four orders of magnitude tighter than the
        Belkin manuscript's open-chain form manages on its own cell.
    `leading`
        the `k = 1` term alone, which is the analogue of what the manuscript
        writes for the chain:

            f = ln[ (q^2-1)^2 / (4 q^2 sin^2(pi/n) eps) ]
                / ( 2 ln[ (q^2+1) / (2 q cos(pi/n)) ] )

        Residual `<= 0.094` layers over the same range.
    `asymptotic`
        the large-`n` simplification, `sin(pi/n) -> pi/n`, directly comparable
        to the manuscript's second line for the chain:

            f -> ln[ (q^2-1)^2 n^2 / (4 pi^2 q^2 eps) ]
                 / ( 2 ln[ (q^2+1)/(2q) ] )   + O(1/n^2)

        Residual runs `-4.55` layers at `n = 6` to `-0.02` at `n = 40, q = 3`.

    **`alpha_ring = alpha_chain / 2` exactly**, which is Deneris' Corollary 1's
    factor of two; and note the amplitude grows like `n^2` here against the
    chain's `n`, so the ring's form carries `2 ln n` where the chain's carries
    `ln n`.  That is not a typo and it is the substantive difference between the
    two cells' forms.

    Applies to `relative_weak` as well as `anticoncentration`, because the two
    are equal exactly on this cell for `n >= 6` (`theory.tex`, Claim on
    `anticoncentration = relative_weak`).  **`n = 4` is the exception** and the
    form is not claimed there.
    """
    if mode == 'leading':
        lam1, C1 = periodic_band(n, q)[0]
        return 2.0*math.log(C1/eps)/math.log(1.0/lam1)
    if mode == 'asymptotic':
        a = 1.0/(2.0*math.log((q*q + 1.0)/(2.0*q)))
        return a*math.log((q*q - 1.0)**2*n*n
                          / (4.0*math.pi**2*q*q*eps))
    if mode != 'full':
        raise ValueError(f"{mode!r}: one of 'full', 'leading', 'asymptotic'")
    lo, hi = 0.5, 4000.0
    for _ in range(200):
        mid = 0.5*(lo + hi)
        if periodic_curve(n, q, mid) > eps:
            lo = mid
        else:
            hi = mid
    return 0.5*(lo + hi)


def paper_model(n, q=Q, mode='entangled_boundaries'):
    """ `(alpha, beta)` of `f(n, q, eps) = alpha (ln n - ln eps) + beta`.

    Transcribed from `theory/sources/belkin_2designs.tex`, equations
    `eq:brickwork_alpha` and `eq:brickwork_beta` (the `entangled_boundaries`
    mode) and the unlabelled pair in the anticoncentration section that
    *"differ ... only slightly, in the numerator of beta"* (the `collision`
    mode).  **Open boundary conditions only** -- the paper says the periodic
    case follows "by a similar strategy" and does not carry it out, so there is
    no published form for that cell and `mode` has no periodic entry.

        alpha = 1 / ln[ (q^2+1) / (2 q cos(pi/n)) ]
        beta  = 1 + alpha ln[ N(n,q) / D(n,q) ]
        N     = 4 cot^2(pi/n) * X^2
                X = (q^2+1)^2 - 4 q^2 cos(2 pi/n)   (entangled boundaries)
                X = (q^2-1)^2                       (collision probability)
        D     = n^2 [q^8 - 2(q^4-1) q^2 cos(2 pi/n) - 1]
                + n [4 q^4 cos(4 pi/n) - 4 q^4]

    Note `1/alpha = ln(1/sqrt(lambda_1))` with `lambda_1` the cell's own
    `predicted_period_lam1`: `lambda_1 = [(p-r) cos(pi/n)]^2` and
    `p - r = 2q/(q^2+1)`, so `sqrt(lambda_1) = 2q cos(pi/n)/(q^2+1)`.  **The
    paper's alpha and this repo's independently-verified closed-form gap are the
    same statement**, which is a real cross-check and is asserted in
    `tests/test_brickwork_tn.py` rather than left as a remark.

    `f` is a LOWER BOUND on the depth in the paper's own framing -- it is the
    dominant eigenspace's contribution -- and the paper calls it "merely a very
    good approximation".  Quoting it as a prediction is a claim about how good;
    that is what the comparison here measures.
    """
    w = 2.0*math.pi/n
    alpha = 1.0/math.log((q*q + 1.0)/(2.0*q*math.cos(math.pi/n)))
    if mode == 'entangled_boundaries':
        X = (q*q + 1.0)**2 - 4.0*q*q*math.cos(w)
    elif mode == 'collision':
        X = (q*q - 1.0)**2
    else:
        raise ValueError(
            f'{mode!r}: the paper gives two open-boundary forms, '
            f"'entangled_boundaries' and 'collision'. There is no published "
            f'periodic form -- it says the periodic case follows "by a '
            f'similar strategy" and does not carry it out.')
    cot = 1.0/math.tan(math.pi/n)
    num = 4.0*cot*cot*X*X
    den = (n*n*(q**8 - 2.0*(q**4 - 1.0)*q*q*math.cos(w) - 1.0)
           + n*(4.0*q**4*math.cos(2.0*w) - 4.0*q**4))
    beta = 1.0 + alpha*math.log(num/den)
    return alpha, beta


def paper_depth(n, eps, q=Q, mode='entangled_boundaries'):
    """ `f(n, q, eps)` in LAYERS. """
    a, b = paper_model(n, q, mode)
    return a*(math.log(n) - math.log(eps)) + b


def model_comparison(reach, q=Q, eps_targets=EPS_TARGETS,
                     mode='entangled_boundaries'):
    """ Measured depth-to-reach against `paper_depth`, per `(n, eps)`.

    Reports the residual in LAYERS and its drift in `n`, because the claim the
    paper makes is not that the residual is zero -- `f` is a lower bound built
    from one eigenspace -- but that it is small and shrinking.  A residual that
    is constant in `n` at every `eps` is a much stronger statement than a small
    one, so the drift is the reported quantity and the offset is reported
    beside it.
    """
    out = []
    for rec in reach:
        n = rec['n']
        row = dict(n=n)
        for e in eps_targets:
            got = rec.get(f'T_{e:g}')
            if got is None:
                row[f'resid_{e:g}'] = None
                continue
            row[f'resid_{e:g}'] = float(got - paper_depth(n, e, q, mode))
        out.append(row)
    drift = {}
    for e in eps_targets:
        pts = [(r['n'], r[f'resid_{e:g}']) for r in out
               if r.get(f'resid_{e:g}') is not None]
        if len(pts) >= 3:
            v = [p[1] for p in pts]
            drift[f'{e:g}'] = dict(
                first_n=pts[0][0], last_n=pts[-1][0],
                first=float(v[0]), last=float(v[-1]),
                spread=float(max(v) - min(v)),
                slope_per_ln_n=float(np.polyfit(
                    np.log([p[0] for p in pts]), v, 1)[0]))
    return out, drift


# --------------------------------------------------------- accuracy control
def rtol_agreement(ens, n, b, q=Q, sector='same', rtols=(1e-9, 1e-12),
                   chi_max=tn.DEFAULT_CHI_MAX, window=(1e-6, 1e-1),
                   depth_cap=DEPTH_CAP):
    """ Run the same curve at two truncation tolerances and report the spread.

    **This is the accuracy statement wherever there is no dense reference**, and
    it is not optional: a truncated route is only as good as the evidence that
    its truncation does not matter, and `n >= 13` has no exact route to compare
    against in this repo.  The comparison is restricted to the working window,
    because outside it the curve passes through values where a relative
    difference is not meaningful -- at very small `T` `eps` is `O(1)` and moving,
    and below the window it is below what anything quotes.
    """
    curves = {}
    for rt in rtols:
        t = tn.Truncation(chi_max=chi_max, rtol=rt)
        rows, meta = diagonal_curve(ens, n, b, q, sector, trunc=t,
                                    eps_stop=window[0]/100.0,
                                    depth_cap=depth_cap)
        curves[rt] = (rows, meta)
    base = curves[min(rtols)][0]
    ref = {r['T']: r['eps'] for r in base}
    out = dict(n=n, label=int(b), rtols=list(rtols), window=list(window))
    for rt in rtols:
        rows = curves[rt][0]
        d = [abs(r['eps'] - ref[r['T']])/abs(ref[r['T']])
             for r in rows if r['T'] in ref and ref[r['T']] != 0.0
             and window[0] <= abs(ref[r['T']]) <= window[1]]
        out[f'max_rel_dev_{rt:g}'] = float(max(d)) if d else None
        out[f'bond_{rt:g}'] = curves[rt][1]['truncation']['max_bond']
        out[f'cost_{rt:g}'] = curves[rt][1]['cost_seconds']
    return out


# ------------------------------------------------------------- cross-route
def dense_cross_check(ens, n, q=Q, sector='same', depth=8, labels=None,
                      trunc=None):
    """ Every label, every depth, against the `all_labels_cycle` dense route.

    The gate for this module.  Compared as an ABSOLUTE difference on the
    deviation vector and, separately, as a relative one restricted to depths
    where the dense reference is above its own roundoff floor -- because the
    dense route's floor is `2^n eps_mach` and below it the reference is noise.
    Measured at `n = 4` periodic: the ODD parity block reaches Haar EXACTLY at
    `T = 2`, so its reference deviation is `7e-18` and a relative comparison
    there reports 31 against an absolute agreement of `2e-16`.
    """
    trunc = trunc or tn.Truncation(chi_max=4096, rtol=1e-15)
    cyc = ens.layers(n)
    modes = tn.closed_class_modes(n, q, sector)
    H = K.haar_kernel(n, q, sector)
    S = C._delta(n)
    valid = list(labels if labels is not None else K.valid_rows(n, sector))
    states = {b: tn.deviation_state(n, q, sector, int(b)).canonicalise(0)
              for b in valid}
    floor = 100.0*(1 << n)*np.finfo(float).eps
    worst_abs, worst_rel = 0.0, 0.0
    for t in range(depth):
        S = drv.apply_cycle(S, cyc, q, sector, 1, t0=t % len(cyc))
        Kt = C._read(S, n)
        for b in valid:
            tn.apply_cycle(states[b], cyc, q, sector, 1, t0=t % len(cyc),
                           trunc=trunc, modes=modes)
            got = states[b].to_dense()
            ref = Kt[int(b)] - H[int(b)]
            a = float(np.abs(got - ref).max())
            worst_abs = max(worst_abs, a)
            scale = float(np.abs(ref).max())
            if scale > floor:
                worst_rel = max(worst_rel, a/scale)
    return dict(n=n, q=q, sector=sector, depth=depth, labels=len(valid),
                max_abs_deviation=worst_abs,
                max_rel_deviation_above_floor=worst_rel,
                dense_floor=float(floor),
                truncation=trunc.record())
