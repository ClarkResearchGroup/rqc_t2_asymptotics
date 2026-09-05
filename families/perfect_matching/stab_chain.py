#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The `(j, i)` STABILISER CHAIN: the EXACT per-label mixed-sector readouts at any
Pauli support `h`, any `n`, any depth.

`mixed_chain.marked_layer_matrix` is the `h = 1` special case of this file.
This is that construction one index wider, and the width is what turns the
strong notions' label claim from an `n <= 14` measurement into a computation.

--------------------------------------------------------------------------
WHAT IT IS FOR
--------------------------------------------------------------------------
`relative_strong` and `additive_strong` are quoted to `n = 1024` / `n = 4096`
on the strength of one label -- the weight-one mixed Pauli -- and the
IDENTIFICATION of what is computed with the notion was verified only where the
dense `2^n` route reaches (`n <= 14`; audit F47-F52).  Three facts close that,
and this file is the third:

  1. **Gram / half A.**  The global pair max equals the global diagonal max at
     every `n, q, T`.  The PSD half is `theory/convergence_reductions.tex`
     `prop:haarlayerpsd` `[DERIVED]`; the Gram step is with the Theorist.  NOT
     used as an input here -- this file computes the diagonal, and what the
     diagonal is worth is that theorem's business.
  2. **`S_n` symmetry.**  `K^T(b,b)/pi(b)` depends on `b` only through
     `h(b)`, so a max over `2^n` labels is a max over `n+1` values of `h`.
  3. **This file.**  The exact per-label diagonal AND the exact per-label row
     `l1` functional, at EVERY `h` and every `n`, in `(h+1)(n-h+1)` states.

--------------------------------------------------------------------------
WHY THE `(j, i)` CHAIN IS EXACT -- the lumpability argument in full
--------------------------------------------------------------------------
`mixed_chain.py`'s header proves the `h = 1` case in three lines.  Here is the
same argument at general `h`, written out because the object it lumps is one
index wider and because "exact lumpability must be proved, not assumed".

**(L1) and (L2) are now PROVED, not asserted here.**  They are
`theory/convergence_reductions.tex` `lem:equivariance` (Theorist, 2026-08-31,
commit `76fe0b0`), clauses (1) and (3), together with `lem:gramcollapse` for
the pair-to-diagonal step.  They were written as "handing this to the
Theorist" in the first version of this file and he had proved them the same
afternoon; the statements below are kept because a reader of this file should
not have to open `theory/` to know what the code is entitled to, but the
LICENCE is the lemma and not this docstring.

Fix a query label `b` in the MIXED sector and write `B = supp(b) = {i : b_i =
0}` for its PAULI SUPPORT (the label convention inverts: `a_i = 1` is the
IDENTITY Pauli, `a_i = 0` a non-identity one -- see `extremal_row.py`, which
records this as a live trap).  Put `h = |B|`.

**(L1) The one-layer mixed label kernel is `S_n`-equivariant:**
`K(sigma a, sigma a') = K(a, a')` for every `sigma in S_n`.  Two ingredients:
the uniform perfect-matching measure on `K_n` is `S_n`-invariant (relabelling
sites permutes matchings bijectively and preserves the uniform measure), and
the label kernel of a fixed matching is a product over its edges of one
site-symmetric edge kernel (`recursion.assert_edge_kernel_site_symmetric`), so
relabelling sites carries the matching's kernel to the relabelled matching's
kernel.  It is the load-bearing hypothesis of `mixed_chain.py`'s `(k,s)`
lumping, of `rows.py`'s `n+1`-representative reduction and of this file, and it
now has a numbered proposition rather than three docstrings:
`lem:equivariance` (1), which also carries it to every depth `T`.

**(L2) A `G`-invariant kernel is STRONGLY lumpable on `G`-orbits.**  Let
`G <= S_n` act on labels with `K(ga, ga') = K(a,a')`, and let `O` be a
`G`-orbit.  For `a, a' = ga` in the same orbit,
`sum_{a'' in O} K(a', a'') = sum_{a'' in O} K(ga, g a'') = sum_{a'' in O}
K(a, a'')`, using that `a'' -> g a''` permutes `O`.  So the orbit-to-orbit sum
does not depend on the representative, which IS strong lumpability, and the
lumped chain's powers are the powers of the lumped chain (`M^T` lumps `K^T`).
Standard (Kemeny-Snell), and the half that is NOT immediate from the one-step
identity -- the consequence for POWERS, and the fact that `R_b` is constant on
`Stab(b)`-orbits at every `T`, which is what makes the ROW readout exact and
not merely the class masses -- is `lem:equivariance` (3).

**(L3) The relevant subgroup and its orbits.**  Take `G = Stab(b) = S_B x
S_{B^c}`, which fixes `b`.  Two labels `a, a'` are in the same `G`-orbit iff
their supports agree in size on `B` and on `B^c`, i.e. iff

    (j, i) = ( |supp a & B| , |supp a \\ B| )

agree.  So the orbits are indexed exactly by the pairs `(j, i)` with
`0 <= j <= h`, `0 <= i <= n-h`: `(h+1)(n-h+1)` of them, against `2^n` labels.
At `h = 1` this is `mixed_chain`'s `(k, s)` chain re-coordinatised
(`k = j + i`, `s = j`), which `gate_marked_chain` below checks entry by entry.

**(L4) `b`'s own orbit is a SINGLETON.**  `(j,i) = (h, 0)` says
`supp a & B = B` and `supp a \\ B` empty, i.e. `supp a = B`, i.e. `a = b`.
This is why a per-LABEL diagonal is visible in these coordinates at all:

    K^T(b, b)  =  M^T[ (h,0), (h,0) ]        EXACTLY, every n, q, h, T.

**(L5) The row is orbit-measurable too.**  `K^T(b, a)` is constant on orbits
(apply (L1) with `sigma in Stab(b)`, which fixes `b`), and so is `pi(a)`.
Hence every `l1` row functional of `b` is a sum over the `(h+1)(n-h+1)` orbits:

    TVD_b(T)  =  sum over orbits O of ( P_T[O] - Pi[O] )^+     [MASS coords]

So BOTH strong notions -- the diagonal one and the row one -- are exact here.

--------------------------------------------------------------------------
THE TRANSITION LAW, and it is the part that is not bookkeeping
--------------------------------------------------------------------------
`marked_layer_matrix` gets `h = 1` by conditioning on site 0's partner and
handing the other `n-2` sites to the support-size chain.  That does not
generalise: at `h >= 2` the remaining sites see a matching that is no longer
independent of what the marked sites did, and the joint statistics of `h`
marked sites under a uniform perfect matching are what the auditor priced at a
day and declined to build unreviewed (`docs/auditor_suggestions.md`, F52 gate 2).

The route taken here avoids those statistics entirely.  Colour every site by
its pair of memberships,

    A  = in B, in supp a          (count a)      -- contributes to j'
    B' = in B, NOT in supp a      (count b)      -- contributes to j'
    C  = not in B, in supp a      (count c)      -- contributes to i'
    D  = not in B, not in supp a  (count d)      -- contributes to i'

so a state `(j,i)` of the chain is the colour census `(j, h-j, i, n-h-i)`.
Under a uniform perfect matching of `K_N`, pick ONE distinguished vertex `v`:
its partner is uniform over the other `N-1` vertices, and conditioned on that
partner the remaining `N-2` vertices carry a uniform perfect matching of
`K_{N-2}`.  That is the whole recursion.  Each edge's contribution to
`(j', i')` depends only on the two colours:

  * both endpoints uncoloured-by-support (`B'` or `D`): the pair is the
    identity Pauli on both sites, which `edge_kernel(q,'mixed')` FIXES -- it
    contributes `(0,0)`;
  * otherwise the pair resamples uniformly over the `q^4-1` non-identity
    two-site Paulis, giving 2 non-identity sites with weight `w0` and exactly
    one with weight `w1` each (`mixed_chain.edge_rule`), and WHICH of `j'`,
    `i'` they land in is decided by whether the endpoint is in `B`.

`_edge_law` is those three cases and nothing else.  The recursion is exact,
carries no closed form, and shares no code with `cross_pair_law` -- so the
`h = 1` agreement with `mixed_chain` in `gate_marked_chain` is an INDEPENDENT
check of that file's combinatorics rather than a restatement of it.

--------------------------------------------------------------------------
COORDINATES, said at every use (`PATTERN.md` 0.6 item 3)
--------------------------------------------------------------------------
  * `orbit_multiplicity(n,h)[O] = C(h,j) C(n-h,i)`: how many LABELS are in the
    orbit.  `sum_O m(O) = 2^n`, asserted by `assert_orbit_partition`.
  * `layer_matrix` is ROW-STOCHASTIC on orbits.  A row-stochastic lumped kernel
    is the same array in mass and in density coordinates, so no multiplicity
    appears in it.
  * `orbit_reference` is in **MASS** coordinates:
    `Pi[(j,i)] = C(h,j) C(n-h,i) (q^2-1)^{j+i} / (q^{2n}-1)`, the CLASS mass.
    The per-LABEL measure is `Pi[O]/m(O)`.  At `O = (h,0)` the multiplicity is
    `1`, so there the two coordinates COINCIDE -- which is precisely (L4) and
    is why the diagonal readout needs no reweighting.  Every other readout
    below is a sum over orbits and is in mass coordinates throughout.
  * `Pi[(0,0)] = 0`.  `(0,0)` is the all-ones label, the absorbing identity
    Pauli, and it is the OTHER closed class (`A7`).  Its Haar reference is
    `delta_b`, NOT the support measure (`PATTERN.md` 0.6 item 5); a reference
    that returns `1/(q^{2n}-1)` there is wrong by exactly `1.0`.
  * `h = 0` -- i.e. `b` IS the all-ones label -- is therefore not a state of
    this chain but a separate, exact, trivial case: `K^T(b,b) = 1 = pi_b(b)`,
    so `d = 0` and `TVD = 0`.  It is INCLUDED in every max below and asserted
    to contribute `0` rather than excluded (`PATTERN.md` 0.6 item 5 is explicit
    that excluding it is the wrong repair).

DIRECTION (`PATTERN.md` 0.6 item 1).  `layer_matrix` is a ROW kernel,
`P_{t+1} = P_t M`.  `tvd_curve` propagates rows.  `diagonal_curve` propagates
the deviation in the FUNCTION direction, `u_{t+1} = M u_t`, which is legitimate
only by reversibility -- asserted, not assumed, by `assert_detailed_balance`.
The diagonal readout is blind to a transposition and the `l1` one is not, so
`tvd_curve(transpose=True)` is kept as the demonstration.
"""

import json
import sys
import time
from math import comb, log10
from pathlib import Path

import numpy as np

from . import cap
from .mixed_chain import (assert_detailed_balance, edge_rule,
                          weight_layer_matrix, _big_log10)

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'stab_chain.json'
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/stab_chain.py'

#: THE CORRUPTION KNOB.  `PATTERN.md` 0.8 item 4 / `CONVENTIONS.md`: a gate
#: that has never been seen to fail has not been shown to be a gate.  Set only
#: by `stage_corrupt` and by `tests/test_pm_stab_chain.py`; production code
#: never touches it, and `curves` refuses to run with it set unless the caller
#: passed `allow_corrupt=True`.  Each entry names what it breaks:
#:
#:   `uniform_partner`   -- the distinguished vertex's partner is taken uniform
#:      over the four COLOURS instead of over the `N-1` remaining VERTICES.
#:      That is the class-multiplicity error (C1 Class 1) expressed in this
#:      file's own coordinates: the counts are the multiplicities.
#:   `swap_edge_weights` -- `w0 <-> 2 w1`.  A different ensemble on the same
#:      matching, i.e. the family-independent "wrong layer rule" corruption.
#:   `density_reference` -- the TVD summed over orbits with the PER-LABEL
#:      (density) reference instead of the CLASS MASS one.  C1 Class 1 again,
#:      in the readout rather than in the kernel.
#:   `allones_support_measure` -- `Pi[(0,0)] = 1/(q^{2n}-1)` instead of `0`,
#:      i.e. the mixed all-ones label given the support measure rather than
#:      `delta_b` (`PATTERN.md` 0.6 item 5).
#:   `transpose` -- the applier propagates columns (`PATTERN.md` 0.6 item 1).
_CORRUPT = None

CORRUPTIONS = ('uniform_partner', 'swap_edge_weights', 'density_reference',
               'allones_support_measure', 'transpose')

#: `gate_dense`'s liveness cut, in ABSOLUTE probability on the dense route's
#: deviation.  Above it the relative comparison is not reading the dense
#: route's own round-off; below it, it is.  See `gate_dense`.
LIVE = 1e-6

#: colour -> (in B?, in supp a?).  Order is the recursion's preference order.
_IN_B = (1, 1, 0, 0)
_IN_S = (1, 0, 1, 0)


# --------------------------------------------------------------- the orbits
def orbit_states(n, h):
    """ `[(j, i)]` in a fixed order, `j = |supp a & B|`, `i = |supp a \\ B|`.

    `(0,0)` is FIRST and is the all-ones label / identity Pauli, the absorbing
    closed class.  `(h,0)` is `b` itself and is a singleton orbit (L4).
    """
    return [(j, i) for j in range(h + 1) for i in range(n - h + 1)]


def orbit_multiplicity(n, h):
    """ `m(O) = C(h,j) C(n-h,i)`: how many LABELS the orbit holds. """
    return np.array([comb(h, j)*comb(n - h, i) for (j, i) in orbit_states(n, h)],
                    dtype=float)


def assert_orbit_partition(n, h):
    """ `sum_O m(O) = 2^n`, exactly, in integers.

    C1's Class-1 note asks for this beside the multiplicity check: a dropped or
    double-counted orbit is a DIFFERENT bug from a dropped multiplicity and
    nothing else here would see it.  Done in Python ints, so it is an identity
    and not a tolerance.
    """
    tot = sum(comb(h, j)*comb(n - h, i)
              for j in range(h + 1) for i in range(n - h + 1))
    if tot != 1 << n:
        raise AssertionError(
            f'the (j,i) orbits of Stab(b) do not partition the label space at '
            f'n={n}, h={h}: sum_O m(O) = {tot} != 2^{n} = {1 << n}')
    return tot


def orbit_reference(n, h, q):
    """ `(Pi, log10_Pi)` in **MASS** coordinates:
    `Pi[(j,i)] = C(h,j) C(n-h,i) (q^2-1)^{j+i} / (q^{2n}-1)`, and `0` at
    `(0,0)`.

    `(0,0)` is the other closed class (`A7`) and its Haar row is `delta`, not
    the support measure -- returning `1/(q^{2n}-1)` there is `PATTERN.md` 0.6
    item 5's error, wrong by exactly `1.0`.

    Exact big-integer numerator and denominator with one correctly-rounded
    division, plus a separate exact `log10`, for the same reason
    `mixed_chain.weight_reference` does it: `Pi[(h,0)] = (q^2-1)^h/(q^{2n}-1)`
    underflows float64 from about `n = 512` and the alternative is a silent
    zero.  The float vector is what the small-`n` gates use; the log vector is
    what every large-`n` readout uses.
    """
    Z = q**(2*n) - 1
    st = orbit_states(n, h)
    z0 = 1 if _CORRUPT == 'allones_support_measure' else 0
    num = [z0 if (j == 0 and i == 0) else
           comb(h, j)*comb(n - h, i)*(q*q - 1)**(j + i) for (j, i) in st]
    Pi = np.array([x/Z for x in num], dtype=float)
    lZ = _big_log10(Z)
    lg = np.array([-np.inf if x == 0 else _big_log10(x) - lZ for x in num])
    return Pi, lg


# ------------------------------------------------------- the transition law
def _edge_law(x, y, w0, w1):
    """ `((dj, di, prob), ...)` for one matched pair of colours `(x, y)`.

    Read the three cases off `edge_kernel(q,'mixed')` via `edge_rule`, never
    restated: an identity/identity pair is FIXED, anything else resamples
    uniformly over the `q^4-1` non-identity two-site Paulis.
    """
    if _CORRUPT == 'swap_edge_weights':
        w0, w1 = 2.0*w1, w0/2.0
    if not (_IN_S[x] or _IN_S[y]):
        return ((0, 0, 1.0),)                      # both identity: fixed
    nb = _IN_B[x] + _IN_B[y]
    if nb == 2:
        return ((2, 0, w0), (1, 0, 2.0*w1))
    if nb == 1:
        return ((1, 1, w0), (1, 0, w1), (0, 1, w1))
    return ((0, 2, w0), (0, 1, 2.0*w1))


def _census_law(a, b, c, d, laws, memo, base, sink=None):
    """ The joint law of `(j', i')` for a uniform PM on a colour census.

    Returns a `(a+b+1, c+d+1)` array.  Exact; see the module docstring for the
    one-vertex conditioning that is the whole recursion.  `base` is either
    `None` (recurse to the empty matching -- fully self-contained) or a dict
    `{N: weight_layer_matrix(N, q)}` used to short-circuit the `a+b == 0`
    corner, which is exactly the support-size chain.  The two are gated against
    each other by `gate_bases`; the recursive one is the definition.

    `sink`, if given, is `census_memo.entry` and is called instead of writing
    `memo[key]` directly, so the sharing bookkeeping lives in one place.  The
    ARITHMETIC is untouched by it -- see `census_memo` for why the shared
    route is bit-identical rather than merely close.
    """
    key = (a, b, c, d)
    got = memo.get(key)
    if got is not None:
        return got
    put = (lambda k, v: memo.__setitem__(k, v)) if sink is None else sink
    N = a + b + c + d
    if N == 0:
        out = np.ones((1, 1))
        put(key, out)
        return out
    if base is not None and a == 0 and b == 0:
        out = base[c + d][c].reshape(1, c + d + 1).copy()
        put(key, out)
        return out
    cnt = [a, b, c, d]
    cv = next(t for t in range(4) if cnt[t] > 0)
    cnt[cv] -= 1
    out = np.zeros((a + b + 1, c + d + 1))
    live = sum(1 for t in range(4) if cnt[t] > 0)
    for y in range(4):
        if cnt[y] == 0:
            continue
        p = (1.0/live) if _CORRUPT == 'uniform_partner' else cnt[y]/(N - 1.0)
        rest = list(cnt)
        rest[y] -= 1
        sub = _census_law(rest[0], rest[1], rest[2], rest[3], laws, memo,
                          base, sink)
        r0, r1 = sub.shape
        for dj, di, pr in laws[(cv, y)]:
            out[dj:dj + r0, di:di + r1] += (p*pr)*sub
    put(key, out)
    return out


def peak_memo_bytes(n):
    """ Bytes the census memo holds AT ITS PEAK, counted rather than guessed.

    The live set at `h` is `{(a,b,c,d): a+b <= h, c+d <= n-h}` with
    `a+b+c+d = n (mod 2)`, and the entry for `(a,b,c,d)` is `(a+b+1)(c+d+1)`
    doubles.  Grouping by `(s, t) = (a+b, c+d)` -- `(s+1)` choices of `(a,b)`,
    `(t+1)` of `(c,d)` -- the peak is a closed `O(n)` sum, so this costs
    nothing and can be called before allocating.

    What is returned is the enclosing BOX, and it is returned deliberately:
    this number is a **REFUSAL, not an estimate** (C5: a bound is a gate or an
    error bar, never both), so it must err upward and must not carry a fitted
    constant that can go stale.  The set the recursion actually reaches is a
    measured **0.58-0.62** of the box, flat in `n`:

        n                48     64     80     88     96    100    (q = 2)
        reached, GiB   0.070  0.351  1.249  2.157  3.557  4.502
        box,     GiB   0.114  0.586  2.117  3.676  6.093  7.728
        ratio          0.61   0.60   0.59   0.59   0.58   0.58

    so read the return value as "certainly no more than this, and about 0.6
    of it in practice".

    **This is the resource that binds this sweep.**  The peak is at `h = n/2`
    and grows like `n^6`, so `n = 100` is at **96% of the project memory
    ceiling** (7.73 GiB of a 8.0 GiB ceiling on a 24 GiB machine) while its
    wall time, 76.8 s, is at 64% of the cap.  Time is not the wall here.  Nor
    is the peak a cost of sharing the memo across `h`: the per-`h` memo holds
    the same set (`census_memo`).
    """
    sq = [(u + 1)**2 for u in range(n + 1)]
    pre = [[0, 0] for _ in range(n + 2)]
    for u in range(n + 1):
        pre[u + 1][0] = pre[u][0] + (sq[u] if u % 2 == 0 else 0)
        pre[u + 1][1] = pre[u][1] + (sq[u] if u % 2 == 1 else 0)
    best = 0
    for h in range(n + 1):
        tot = 0
        for par in (0, 1):
            tot += pre[h + 1][par]*pre[n - h + 1][(n - par) % 2]
        best = max(best, tot)
    return 8*best


class census_memo:
    """ One census memo SHARED ACROSS AN ASCENDING SWEEP OVER `h`, with exact
    interval eviction.  The all-`h` argmax sweep's whole cost is here.

    THE LICENCE, and it is what makes the eviction exact rather than a
    heuristic.  `_census_law`'s key `(a, b, c, d)` **does not mention `h`**:
    `h` enters only through which top-level keys get asked for, and the
    top-level key for `(h, j, i)` is `(j, h-j, i, n-h-i)`.  A key is reachable
    from it iff `a <= j`, `b <= h-j`, `c <= i`, `d <= n-h-i`, so

        key `(a,b,c,d)` is used by EXACTLY the `h` in `[a+b, n-c-d]`,

    a CONTIGUOUS interval.  Sweeping `h` upward, a key may therefore be
    retired the moment `h` passes `n - (c+d)` and can never be asked for
    again.  `retire(h)` drops the whole `c+d == n-h` bucket in one pop.

    WHAT THIS COSTS IN MEMORY: **nothing.**  The live set at `h` is
    `{a+b <= h, c+d <= n-h}`, which is exactly the set the per-`h` memo it
    replaces already had to hold.  Measured, `q=2`, peak live memo:

        n = 32/48/64: 0.008 / 0.070 / 0.351 GiB, IDENTICAL to the per-h memo.

    `docs/optimizations.md` recorded this trick as REJECTED at "11x faster, 1.5 GB
    at n=64".  The 1.5 GB is the memo with **no** eviction -- the union over
    all `h`, 1.87 GiB measured -- and the union is never needed at once.  The
    peak is `max_h` (per-`h` set), and that is what both routes pay.

    WHAT IT COSTS IN ACCURACY: **nothing, and this is checked, not argued.**
    A memoised entry is the identical array whichever `h` first asked for it,
    so the layer matrices are BIT-IDENTICAL, not merely close --
    `test_shared_census_memo_is_bit_identical` compares 264 of them
    (`q = 2,3,5`, `n = 4..18`, every `h`) with `array_equal`, and the same
    check run against a deliberately mis-keyed memo fails on the first one.

    Measured speedup, `q=2`, all-`h` sweep, `T <= 40`, absolute gauge, load
    average 3.6-6.7 with no competing job, swap flat (NOT under load):

        n  = 32     48     64      80      88      96     100
        per-h  1.74   12.46  54.21   --      --      --      --      s
        shared 0.50    2.67   9.36   25.54   39.10   61.63   76.75  s
        speedup 3.5x   4.7x   5.8x

    The `n = 100` run is 4.50 GiB of live memo and 4.83 GiB peak RSS and did
    push ~0.66 GB to swap on the machine as it stood, so its 76.75 s is a
    slight over-read.  **The binding resource at `n = 100` is MEMORY, and it
    is the memory the per-`h` route already needed** (see `stage_argmax100`).
    """

    def __init__(self, n):
        self.n = n
        self.memo = {}
        self.by_t = {}
        self._last_h = 0

    def entry(self, key, value):
        self.memo[key] = value
        self.by_t.setdefault(key[2] + key[3], []).append(key)

    def retire(self, h):
        """ Drop every key whose `h`-interval ends at `h`.  Call after `h`. """
        if h < self._last_h:
            raise ValueError(
                f'census_memo.retire went backwards ({h} after {self._last_h}). '
                f'The eviction is exact only for an ASCENDING sweep: a key is '
                f'used by h in [a+b, n-c-d], so a descending caller retires '
                f'keys it is about to ask for again. Answers stay bit-'
                f'identical -- a retired key is simply recomputed -- but the '
                f'speedup does not, so this refuses rather than lying about '
                f'the cost.')
        self._last_h = h
        for key in self.by_t.pop(self.n - h, ()):
            self.memo.pop(key, None)

    def live_bytes(self):
        return sum(v.size for v in self.memo.values())*8


def layer_matrix(n, h, q, base='recursive', memo=None):
    """ `M[(j,i), (j',i')]`, ROW-STOCHASTIC, one PM layer, `(h+1)(n-h+1)`
    states.

    `base='recursive'` is the definition and is self-contained: it shares no
    combinatorics with `mixed_chain`.  `base='weight_chain'` short-circuits the
    `a+b == 0` corner with `mixed_chain.weight_layer_matrix` and clears the
    memo per row, which is what makes large `n` at small `h` affordable in
    memory; `gate_bases` checks the two agree.  **The choice is between two
    EXACT routes** -- no approximation is being selected here.

    `(0,0)` is absorbing (`M[(0,0),(0,0)] = 1`), which the recursion produces on
    its own: with no coloured-by-support site every pair is identity/identity
    and is fixed.
    """
    w0, w1 = edge_rule(q)
    laws = {(x, y): _edge_law(x, y, w0, w1)
            for x in range(4) for y in range(4)}
    st = orbit_states(n, h)
    idx = {s: k for k, s in enumerate(st)}
    tab = None
    if base == 'weight_chain':
        tab = {N: weight_layer_matrix(N, q)
               for N in range(max(0, n - 2*h), n - h + 1) if N % 2 == 0}
    elif base != 'recursive':
        raise ValueError(f'base must be recursive|weight_chain, got {base!r}')
    if memo is not None and base != 'recursive':
        raise ValueError('a shared census_memo is only meaningful for '
                         "base='recursive'; base='weight_chain' clears its "
                         'memo per row on purpose, which is what makes large '
                         'n at small h affordable.')
    cache = {} if memo is None else memo.memo
    sink = None if memo is None else memo.entry
    W = n - h + 1
    M = np.zeros((len(st), h + 1, W))
    for (j, i) in st:
        f = _census_law(j, h - j, i, n - h - i, laws, cache, tab, sink)
        M[idx[(j, i)], :f.shape[0], :f.shape[1]] = f
        if tab is not None:
            cache.clear()
    # `orbit_states` is `(j, i)` in row-major order, so the state index IS
    # `j*(n-h+1) + i` and the placement above is a reshape, not a scatter.
    # Doing it as a Python loop over nonzeros costs `O(n^4)` interpreter steps
    # and was 60 s at `n = 64`; this is 0.5 s.
    return M.reshape(len(st), len(st))


# ----------------------------------------------------------------- the gates
def assert_row_stochastic(M, tol=1e-12, what='(j,i) stabiliser chain'):
    """ `M 1 = 1`.  Cheap, and it is the check the recursion's slice arithmetic
    would break first if an edge law lost mass off the end of an array. """
    r = float(np.abs(M.sum(axis=1) - 1.0).max())
    if r > tol:
        raise AssertionError(f'{what}: max|row sum - 1| = {r:.3e}')
    return r


def gate_bases(n, h, q):
    """ `base='recursive'` against `base='weight_chain'`, entrywise.

    Not a restatement: the recursive route never calls `cross_pair_law` or
    `_touched_law`, so this is the self-contained construction checked against
    `mixed_chain`'s closed-form combinatorics on the same object.
    """
    A = layer_matrix(n, h, q, 'recursive')
    B = layer_matrix(n, h, q, 'weight_chain')
    return float(np.abs(A - B).max())


def gate_marked_chain(n, q, depths=(1, 2, 4, 8)):
    """ `h = 1` against `mixed_chain.marked_layer_matrix`, on the two readouts.

    The `(k,s)` chain is this chain at `h = 1` under the change of coordinates
    `k = j + i`, `s = j`.  Both routes are exact, so this must agree to
    round-off -- and because the two derivations share no combinatorics, an
    agreement is evidence about both.
    """
    from . import mixed_chain as MC
    Mm = MC.marked_layer_matrix(n, q)
    Pim, _ = MC.marked_reference(n, q)
    i11 = MC.marked_states(n).index((1, 1))
    M = layer_matrix(n, 1, q)
    Pi, _ = orbit_reference(n, 1, q)
    st = orbit_states(n, 1)
    i0 = st.index((1, 0))
    p, pm = np.zeros(len(Pi)), np.zeros(len(Pim))
    p[i0] = pm[i11] = 1.0
    dd, dt, t = 0.0, 0.0, 0
    for T in sorted(depths):
        while t < T:
            p, pm, t = p @ M, pm @ Mm, t + 1
        dd = max(dd, abs(p[i0]/Pi[i0] - pm[i11]/Pim[i11]))
        dt = max(dt, abs(float(np.maximum(p - Pi, 0.0).sum())
                         - float(np.maximum(pm - Pim, 0.0).sum())))
    return dd, dt


def dense_reference(n, q, depths):
    """ `{h: {T: (diagonal deviation, TVD)}}` from the full `2^n` route.

    THE INDEPENDENT SIDE OF THE GATE.  It shares the definition of the object
    (`shared.kernels`' moment tensor and projectors) and nothing built on it:
    no orbit, no lumping, no closed-form reference beyond `haar_row`, which is
    the same closed form `rows.py` already gates against the layer's fixed
    point.  `PATTERN.md` 0.1 is the rule this implements.

    COORDINATES.  Both returned numbers are PER-LABEL quantities of one query
    row `b`: the first is `K^T(b,b)/pi(b) - 1` with `pi(b)` the per-label
    measure, the second is `sum_a (K^T(b,a) - pi(a))^+` over all `2^n` labels.

    **`rows.row_functionals`, NOT `shared.notions.row_functionals`.**  The
    shared one reads `K[i,i]` for the diagonal, which is the wanted entry only
    on a SQUARE kernel; on an `(n+1) x 2^n` block of representative rows the
    wanted entry is `K[i, rows[i]]`.  Writing the shared call here returned
    `-1.0` at `T = 1` and a `2.6e4` relative gate failure -- the failure was
    loud, but the same slip in a route with no gate would have been a plausible
    curve.  `rows.py` already carries the corrected version (SF4).

    The pair max is returned alongside so the Gram/half-A statement can be
    MEASURED here rather than assumed: `max_b pair` vs `max_b |diagonal|`.
    """
    from . import recursion as RC, rows as RW
    L = RC.layer_matrix_recursive(n, q, 'mixed')
    rowsel = RW.representative_rows(n)             # weight w -> Pauli support n-w
    H = RW.haar_block(n, q, 'mixed', rowsel)
    RW.assert_reference_is_the_layers_fixed_point(H, L)
    blocks = RW.propagate(L, rowsel, list(depths))
    out, gram = {}, {}
    for T in sorted(depths):
        Kb = blocks[T]
        tvd, pair, diag = RW.row_functionals(Kb, H, rowsel)
        gram[T] = (float(np.max(pair)), float(np.max(np.abs(diag))))
        for w in range(n + 1):
            out.setdefault(n - w, {})[T] = (float(diag[w]), float(tvd[w]))
    del L, blocks
    return out, gram


def gate_dense(n, q, depths=(1, 2, 4, 8, 12)):
    """ The chain against the dense `2^n` route, EVERY `h`, both notions.

    This is the whole verification: it is the only place the two routes
    overlap.

    **THE UNIT OF THE COMPARISON IS NOT THE UNIT OF THE NOTION, and getting
    that wrong makes the gate fail on correct data.**  Both routes compute
    `K^T(b,b)`, a probability; the relative deviation `d = K^T(b,b)/pi(b) - 1`
    divides it by `pi(b) ~ (q^2-1)^h/(q^{2n}-1)`, which is `4.9e-2` at
    `n=8, q=3, h=7` and far smaller elsewhere.  The dense route propagates
    `R_b` directly and carries `~eps_mach` ABSOLUTE on `K^T(b,b)`
    (`PATTERN.md` 0.6 item 6: it is the non-deviation gauge, deliberately, and
    it dies near depth 35), so a *relative* comparison of `d` divides that
    absolute error by `pi(b)` too.  Measured: `q=3, n=8, h=7, T=12` disagrees
    by `1.3e-8` RELATIVE and by `1.6e-17` on `K^T(b,b)` -- i.e. it agrees to
    round-off and the relative number is `eps_mach/pi(b)`.

    So the assertion is taken in the two units the two routes actually share:

      `diag`  ->  `|d_chain - d_dense| * pi(b)`, an absolute error on a
                  probability;
      `tvd`   ->  `|tvd_chain - tvd_dense|`, already absolute, against
                  `shared.notions.row_functional_floor(n) = 2^n eps_mach`.

    The RELATIVE disagreement is still computed and returned per cell, and is
    asserted separately on the LIVE cells -- those where the dense deviation
    clears `LIVE = 1e-6` in absolute probability, which caps the relative
    round-off floor at `eps_mach/LIVE ~ 2e-10` on the diagonal and
    `2^n eps_mach/LIVE` on the TVD.  So the informative comparison is not
    lost, only scoped -- and the scope is stated in the unit that decides it.

    Returns `(err_diag_abs, err_tvd_abs, worst relative on live cells, table,
    gram)`.
    """
    from shared import notions as NO
    ref, gram = dense_reference(n, q, depths)
    Z = q**(2*n) - 1
    floor = float(NO.row_functional_floor(n))
    ed, et, erel, table = 0.0, 0.0, 0.0, []
    for h in range(n + 1):
        d, tv = curves(n, h, q, max(depths))
        pib = (q*q - 1.0)**h/Z if h else 1.0
        for T in sorted(depths):
            rd, rt = ref[h][T]
            ad = abs(d[T - 1] - rd)*pib
            at = abs(tv[T - 1] - rt)
            cd = ad/pib/max(abs(rd), 1e-300)
            ct = at/max(abs(rt), 1e-300)
            # Liveness is per quantity and is stated in the unit the dense
            # route's floor lives in: a cell counts only where the dense
            # deviation clears `LIVE` in ABSOLUTE probability, which caps the
            # relative floor at `eps_mach/LIVE` (diagonal) and
            # `2^n eps_mach/LIVE` (TVD).  Without it the relative comparison
            # is reporting the dense route's round-off and nothing else.
            live_d, live_t = abs(rd)*pib > LIVE, rt > LIVE
            if h == 0:
                # PATTERN 0.6 item 5: the all-ones row is INCLUDED and
                # asserted to contribute 0, not excluded.
                # The chain's side is EXACTLY 0 by construction; the dense
                # side is a computed ratio and carries round-off (`-2.2e-16`
                # at n=8, q=2, T=1), so it gets eps and the chain gets 0.
                if d[T - 1] or tv[T - 1] or abs(rd) > 64*np.finfo(float).eps \
                        or abs(rt) > 64*np.finfo(float).eps:
                    raise AssertionError(
                        f'the all-ones row (h=0) must contribute exactly 0 to '
                        f'both strong notions; got chain d={d[T-1]!r}, tvd='
                        f'{tv[T-1]!r}, dense d={rd!r}, tvd={rt!r} at n={n}, '
                        f'q={q}, T={T}')
                live_d = live_t = False
            ed, et = max(ed, ad), max(et, at)
            if live_d:
                erel = max(erel, cd)
            if live_t:
                erel = max(erel, ct)
            table.append(dict(h=h, T=T, diag=d[T - 1], diag_dense=rd,
                              tvd=tv[T - 1], tvd_dense=rt, abs_diag=ad,
                              abs_tvd=at, rel_diag=cd, rel_tvd=ct,
                              live_diag=live_d, live_tvd=live_t))
    return ed, et, erel, table, gram


def gate_lumpability(n, h, q):
    """ STRONG LUMPABILITY, measured on the full `2^n` kernel.

    The largest disagreement between two labels of the SAME orbit about the
    mass they send to each orbit.  A non-zero value would mean the `(j,i)`
    chain is not a factor at all and (L2) does not apply here -- so this is the
    numerical form of the argument, not a consistency check on top of it.
    """
    from . import recursion as RC
    K = RC.layer_matrix_recursive(n, q, 'mixed')
    N = 1 << n
    a = np.arange(N, dtype=np.int64)
    inB = np.array([[(x >> (n - 1 - t)) & 1 for t in range(n)] for x in a])
    supp = inB == 0                                # a_i = 0 <-> non-identity
    B = np.zeros(n, dtype=bool)
    B[:h] = True
    st = orbit_states(n, h)
    idx = {s: k for k, s in enumerate(st)}
    lab = np.array([idx[(int(j), int(i))] for j, i in
                    zip((supp & B).sum(axis=1), (supp & ~B).sum(axis=1))])
    P = np.zeros((N, len(st)))
    P[np.arange(N), lab] = 1.0
    rs = K @ P
    spread = 0.0
    for s in range(len(st)):
        sel = lab == s
        if int(sel.sum()) > 1:
            spread = max(spread, float(np.abs(rs[sel] - rs[sel][0]).max()))
    b = int(sum(1 << (n - 1 - t) for t in range(h, n)))
    row = float(np.abs(rs[b] - layer_matrix(n, h, q)[idx[(h, 0)]]).max())
    return spread, row


# --------------------------------------------------------------- the readouts
def curves(n, h, q, smax, base='recursive', transpose=False, M=None):
    """ `(d, tvd)` as plain float arrays over `T = 1..smax`, the small-`n` form.

    `d[T-1] = K^T(b,b)/pi(b) - 1` -- a PER-LABEL ratio; `pi(b)` is the per-label
    measure and equals the orbit mass at `(h,0)` because that orbit is a
    singleton (L4).
    `tvd[T-1] = sum_O (P_T[O] - Pi[O])^+` -- a sum in MASS coordinates over
    orbits, equal to `sum_a (K^T(b,a) - pi(a))^+` over labels by (L5).

    `h = 0` is the all-ones label and returns exact zeros: its Haar row is
    `delta_b`, so `K^T(b,b)/pi_b(b) - 1 = 0` and its TVD is `0`
    (`PATTERN.md` 0.6 item 5).  Included, not excluded.

    Absolute gauge, no rescaling: this is the gate-range routine and it must
    stay comparable entry for entry with the dense route.  `diagonal_curve`
    and `tvd_curve` below are the deep/large-`n` versions.
    """
    if h == 0:
        return np.zeros(smax), np.zeros(smax)
    assert_orbit_partition(n, h)
    M = layer_matrix(n, h, q, base) if M is None else M
    Pi, _ = orbit_reference(n, h, q)
    if _CORRUPT is None:
        assert_row_stochastic(M)
        assert_detailed_balance(M[1:, 1:], Pi[1:], what=f'(j,i) chain h={h}')
    R = Pi/orbit_multiplicity(n, h) if _CORRUPT == 'density_reference' else Pi
    A = M.T if (transpose or _CORRUPT == 'transpose') else M
    i0 = orbit_states(n, h).index((h, 0))
    P = np.zeros(len(Pi))
    P[i0] = 1.0
    d, tv = np.empty(smax), np.empty(smax)
    for s in range(smax):
        P = P @ A
        d[s] = P[i0]/Pi[i0] - 1.0
        tv[s] = float(np.maximum(P - R, 0.0).sum())
    return d, tv


def diagonal_curve(n, h, q, smax, base='recursive', rescale=1e-100,
                   M=None):
    """ `log10 d(T)`, `T = 1..smax`, in the RATIO (deviation) gauge.

    Same three rules as `mixed_chain.diagonal_curve`, each of which has already
    produced a wrong curve in this family:

    * `u_0 = delta_{i0} - Pi[i0] * ONES`, the constant FUNCTION times a scalar
      -- NOT `delta_{i0} - Pi`, which is the stationary MEASURE and lives in
      the other direction.
    * `lgPi[i0]` is an EXACT `log10`; `Pi[i0]` is `0.0` in float64 past
      `n ~ 512`.
    * `u` is rescaled whenever it gets small, with the decades carried in the
      log, or the curve underflows and returns a spurious crossing.

    One addition: `u -= Pi . u` every step (`PATTERN.md` 0.6 item 6).  It is an
    exact no-op in exact arithmetic and is not one in floating point -- the
    injected stationary component is the one mode that never decays.

    Returns `(log10_d, floored_from)`.  A curve is usable only BELOW
    `floored_from`; past it the propagation has lost the deviation to round-off
    and returns a flat, plausible, wrong constant.
    """
    if h == 0:
        return np.full(smax, -np.inf), 1
    M = layer_matrix(n, h, q, base) if M is None else M
    if _CORRUPT is None:
        assert_row_stochastic(M)
    Pi, lg = orbit_reference(n, h, q)
    i0 = orbit_states(n, h).index((h, 0))
    one = np.zeros(len(Pi))
    one[lg > -np.inf] = 1.0
    u = np.zeros(len(Pi))
    u[i0] = 1.0
    u = u - Pi[i0]*one
    out = np.empty(smax)
    shift, floored, last = 0.0, None, None
    for s in range(1, smax + 1):
        u = M @ u
        u = u - float(Pi @ u)*one            # reproject; exact no-op in R
        m = float(np.abs(u).max())
        if 0.0 < m < rescale:
            u = u/rescale
            shift += log10(rescale)
        v = abs(float(u[i0]))
        out[s - 1] = (log10(v) + shift - lg[i0]) if v > 0 else -np.inf
        if last is not None and out[s - 1] == last and floored is None:
            floored = s
        last = out[s - 1]
    return out, floored


def tvd_curve(n, h, q, smax, base='recursive', transpose=False):
    """ `(y, y_abs, floored_from)` for the `l1` ROW readout, absolute gauge.

    `y = sum_O (P - Pi)^+` in MASS coordinates -- the positive-part form, so
    nothing cancels in the accumulation (`PATTERN.md` section C Phase 1).
    `y_abs = sum_O |P - Pi|` is returned beside it because the FLOOR is read
    off that one: the positive-part curve inherits `sum P - 1` and keeps
    drifting after it floors.  Same convention as
    `mixed_chain.addstrong_curve`, deliberately, so the two are comparable at
    `h = 1`.

    THE NOTION IS `2 max_b TVD`, not the TVD (`prop:add`).  The factor 2 is
    applied in `strong_notions`, once, and never here.
    """
    if h == 0:
        return np.zeros(smax), np.zeros(smax), None
    M = layer_matrix(n, h, q, base)
    Pi, _ = orbit_reference(n, h, q)
    A = M.T if transpose else M
    i0 = orbit_states(n, h).index((h, 0))
    P = np.zeros(len(Pi))
    P[i0] = 1.0
    y, ya = np.empty(smax), np.empty(smax)
    for s in range(smax):
        P = P @ A
        dv = P - Pi
        y[s] = float(np.maximum(dv, 0.0).sum())
        ya[s] = float(np.abs(dv).sum())
    floored = None
    for s in range(1, smax):
        if ya[s] >= ya[s - 1]:
            floored = s + 1
            break
    return y, ya, floored


def tvd_log_curve(n, h, q, smax, base='recursive', rescale=1e-100, M=None):
    """ `log10 TVD_b(T)`, `T = 1..smax`, in the ADDITIVE DEVIATION gauge.

    `mixed_chain.addstrong_curve` propagates `P` itself and subtracts `Pi`;
    that is the ABSOLUTE gauge and it floors -- measured `2.4e-12` at
    `n = 4096` -- which is fine at the depths that route is read at and is not
    fine here, where the point is to reach `T ~ 1.5 n`.  So this one carries
    `w = P - Pi` from the start (`PATTERN.md` 0.6 item 6: the one subtraction
    against the reference happens once, exactly, in the initial condition),
    reprojects `w -= (sum w) Pi` every step -- the additive gauge's exact
    invariant `w . 1 = 0`, which is NOT conditional on `A6` -- and rescales
    when `w` gets small, carrying the decades in the log.

    COORDINATES: MASS.  `w` is a signed measure on ORBITS and
    `sum_O w^+[O] = sum_a (K^T(b,a) - pi(a))^+` over LABELS by (L5).  No
    multiplicity appears; putting one in would be counting it twice.

    Returns `(log10_tvd, floored_from)`.  `floored_from` is the first `T` at
    which `sum_O |w|` stops decreasing -- past it the curve is round-off.
    """
    if h == 0:
        return np.full(smax, -np.inf), 1
    M = layer_matrix(n, h, q, base) if M is None else M
    Pi, _ = orbit_reference(n, h, q)
    i0 = orbit_states(n, h).index((h, 0))
    w = -Pi.copy()
    w[i0] += 1.0
    out = np.empty(smax)
    shift, floored, last = 0.0, None, None
    for t in range(1, smax + 1):
        w = w @ M
        w = w - float(w.sum())*Pi              # reproject; w . 1 = 0
        m = float(np.abs(w).max())
        if 0.0 < m < rescale:
            w = w/rescale
            shift += log10(rescale)
        a = float(np.abs(w).sum())
        pos = float(np.maximum(w, 0.0).sum())
        out[t - 1] = (log10(pos) + shift) if pos > 0 else -np.inf
        if last is not None and a >= last and floored is None:
            floored = t
        last = a
    return out, floored


def strong_notions(n, q, smax, hs=None, base='recursive', share=True):
    """ `relative_strong` and `additive_strong` from the exact per-label
    diagonals and rows, as a max over `h`.

    `relative_strong = max_h |d(h,T)|` USES THE GRAM/DIAGONAL-COLLAPSE THEOREM
    (half A) to replace a max over `4^n` label pairs by a max over diagonals,
    and `S_n` symmetry to replace the max over `2^n` labels by a max over
    `n+1` values of `h`.  It does NOT re-derive either; what is exact here is
    the per-label diagonal itself.  Say it that way round when quoting.

    `additive_strong = 2 max_h TVD(h,T)`; the factor 2 is `prop:add`
    (`(1/2)||Phi_E - Phi_Haar||_diamond = max_b TVD`) and is applied exactly
    once, here.  `measurable_strong` is the same number by `prop:meas` at
    `k = 2` and is never computed twice.

    Returns `(rel, add, argh_rel, argh_add, ties_rel, ties_add)`, each an array
    over `T = 1..smax`; the tie counts are over VALUES OF `h`, not over labels
    -- multiply by `C(n, n-h)` for the label count.  An argmax without a tie
    count beside it is not a finding (`PATTERN.md` 2.1).
    """
    hs = list(range(n + 1)) if hs is None else list(hs)
    # `share`: one census memo across the whole ASCENDING `h` sweep, retired
    # by the exact `h`-interval (`census_memo`).  Bit-identical, and its live
    # set is the per-`h` set it replaces, so it is free in memory as well.
    # `hs` must be ascending for the retirement to be exact; it is refused
    # rather than silently slowed if it is not.
    mem = None
    if share and base == 'recursive' and hs == sorted(hs):
        mem = census_memo(n)
    D = np.zeros((len(hs), smax))
    V = np.zeros((len(hs), smax))
    for k, h in enumerate(hs):
        M = None if h == 0 else layer_matrix(n, h, q, base, memo=mem)
        d, tv = curves(n, h, q, smax, base, M=M)
        D[k], V[k] = np.abs(d), tv
        if mem is not None and h:
            mem.retire(h)
        del M
    rel, add = D.max(axis=0), 2.0*V.max(axis=0)
    ar = [hs[t] for t in D.argmax(axis=0)]
    aa = [hs[t] for t in V.argmax(axis=0)]
    tr = (D >= D.max(axis=0)[None, :]*(1 - 1e-12)).sum(axis=0)
    ta = (V >= V.max(axis=0)[None, :]*(1 - 1e-12)).sum(axis=0)
    # `h = 1` attains the max, to the tie tolerance -- which is the claim that
    # survives saturation.  At shallow depth many `h` have `TVD = 1` to 16
    # digits (`n = 48`, `T = 1`: EIGHT of them, and the bare `argmax` returns
    # `h = 3`), so "h=1 is THE argmax" is false there for a round-off reason
    # and "h=1 is AN argmax" is true at every cell measured.  `PATTERN.md` 2.1:
    # report the tie count and do not read an argmax out of a saturated max.
    k1 = hs.index(1) if 1 in hs else None
    at_r = D[k1] >= D.max(axis=0)*(1 - 1e-12) if k1 is not None else None
    at_a = V[k1] >= V.max(axis=0)*(1 - 1e-12) if k1 is not None else None
    return rel, add, ar, aa, tr, ta, D, V, at_r, at_a


# ------------------------------------------------------------------ records
def record(rows, **kw):
    row = dict(family='perfect_matching', notion=None, sector='mixed',
               q=None, n=None, T=None, value=None, unit=None, eps_unit=None,
               route=None, status='[V]', tolerance=None, cost_seconds=None,
               identification=None, identification_range=None,
               generated_by=GENERATED_BY, code_version=CODE_VERSION)
    row.update(kw)
    rows.append(row)


def write(rows, stage):
    OUT.parent.mkdir(parents=True, exist_ok=True)
    blob = json.loads(OUT.read_text()) if OUT.exists() else {}
    blob[stage] = rows
    OUT.write_text(json.dumps(blob, indent=1, sort_keys=True,
                              default=float) + '\n')
    print(f'wrote {len(rows)} rows to {OUT} under stage {stage!r}')


IDENT = 'exact per-label diagonal and row from the (j,i) Stab(b) orbit chain'
IDENT_RANGE = dict(exact_in='n, q, h, T -- no label claim, no lumping claim',
                   gated_against_dense='q=2,3; n=8,10,12; every h; T<=12',
                   depends_on=('Gram/half-A for pair->diagonal (Theorist); '
                               'S_n for label->weight class'))


# ------------------------------------------------------------------- stages
_GATE_UNIT = {
    'diagonal_abs': 'absolute error on K^T(b,b), a probability',
    'tvd_abs': 'absolute error on TVD (mass coordinates)',
    'relative_on_live_cells': 'relative, cells > 1e3 x the dense floor only',
    'lumpability_spread': 'absolute, orbit-to-orbit mass, within-orbit spread',
    'lumped_row_vs_dense': 'absolute, one-layer orbit row',
    'h1_vs_marked_chain': 'absolute, both readouts',
    'recursive_vs_weight_chain_base': 'absolute, entrywise on M',
    'global_pairmax_over_diagmax_minus_1': 'ratio - 1 (Gram / half A)',
}


def _GATE_TOL(n):
    """ The gate's tolerances, each in the unit its quantity is measured in.

    The two comparison tolerances are the DENSE route's floor, not a chosen
    constant: it propagates `R_b` in the absolute gauge, so `K^T(b,b)` carries
    `~eps_mach` absolute and the TVD carries `2^n eps_mach`
    (`shared.notions.row_functional_floor`).  A single `1e-9` relative
    tolerance across all cells was tried first and fails on correct data at
    `q = 3, n = 8, h = 7, T = 12` -- see `gate_dense`.
    """
    from shared import notions as NO
    f = float(NO.row_functional_floor(n))
    return {'diagonal_abs': 1e3*np.finfo(float).eps, 'tvd_abs': 1e3*f,
            'relative_on_live_cells': 1e-8, 'lumpability_spread': 1e-12,
            'lumped_row_vs_dense': 1e-12, 'h1_vs_marked_chain': 1e-10,
            'recursive_vs_weight_chain_base': 1e-12,
            'global_pairmax_over_diagmax_minus_1': 1e-12}


def _assert_gate(n, q, ed, et, erel):
    tol = _GATE_TOL(n)
    bad = [f'{k} = {v:.3e} > {tol[k]:.3e}' for k, v in
           (('diagonal_abs', ed), ('tvd_abs', et),
            ('relative_on_live_cells', erel)) if v > tol[k]]
    if bad:
        raise AssertionError(
            f'the (j,i) chain disagrees with the dense 2^n route at n={n}, '
            f'q={q}: ' + '; '.join(bad) + '. The chain claims to be EXACT, so '
            f'a disagreement above the dense route\'s own round-off floor is '
            f'a refutation of the lumping, not a tolerance question.')


def stage_gate(sizes=(8, 10, 12), qs=(2, 3), depths=(1, 2, 4, 8, 12)):
    """ The dense-route gate: every `h`, both notions, both `q`. """
    # 2.5 s measured (n=8,10,12 x q=2,3, load 7.4).  The 12.0 s this was
    # predicted at was already a 4.8x over-estimate before the census memo
    # was shared; the miss was hidden because nothing re-ran it.
    tok = cap.predict('stab_chain: dense gate to n=12, 2 q', 3.0, ns=max(sizes))
    out = []
    print(f'{"n":>3} {"q":>2} {"abs diag":>10} {"abs tvd":>10} {"rel(live)":>10} '
          f'{"lump":>9} {"h=1 vs (k,s)":>13} {"bases":>9} {"gram-1":>9} {"s":>6}')
    for n in sizes:
        for q in qs:
            t0 = time.time()
            ed, et, erel, table, gram = gate_dense(n, q, depths)
            sp, rw = gate_lumpability(n, 2, q)
            dd, dt = gate_marked_chain(n, q)
            bs = max(gate_bases(n, h, q) for h in range(1, n + 1))
            gr = max(abs(a/b - 1.0) for a, b in gram.values())
            dt_s = round(time.time() - t0, 3)
            print(f'{n:3d} {q:2d} {ed:10.2e} {et:10.2e} {erel:10.2e} '
                  f'{sp:9.2e} {max(dd, dt):13.2e} {bs:9.2e} {gr:9.2e} '
                  f'{dt_s:6.2f}')
            for what, v in (('diagonal_abs', ed), ('tvd_abs', et),
                            ('relative_on_live_cells', erel),
                            ('lumpability_spread', sp),
                            ('lumped_row_vs_dense', rw),
                            ('h1_vs_marked_chain', max(dd, dt)),
                            ('recursive_vs_weight_chain_base', bs),
                            ('global_pairmax_over_diagmax_minus_1', gr)):
                record(out, notion='relative_strong', n=n, q=q, value=v,
                       unit=_GATE_UNIT[what],
                       route=f'gate: {what}, (j,i) chain vs dense 2^n',
                       tolerance=_GATE_TOL(n)[what], cost_seconds=dt_s,
                       identification=IDENT, identification_range=IDENT_RANGE)
            _assert_gate(n, q, ed, et, erel)
    cap.check(tok)
    write(out, 'gate')


def stage_gate14(qs=(2,), depths=(1, 2, 4, 8, 12)):
    """ The same gate at `n = 14`, split off because the dense layer is
    `8*4^14` = 2.00 GiB and is the family's recorded dense wall. """
    tok = cap.predict('stab_chain: dense gate at n=14', 20.0, ns=14)
    cap.predict_bytes('stab_chain: dense layer at n=14', 8*(4**14))
    out = []
    for q in qs:
        t0 = time.time()
        ed, et, erel, table, gram = gate_dense(14, q, depths)
        dt_s = round(time.time() - t0, 3)
        gr = max(abs(a/b - 1.0) for a, b in gram.values())
        print(f'n=14 q={q} absdiag {ed:.2e} abstvd {et:.2e} rel(live) '
              f'{erel:.2e} gram {gr:.2e}  {dt_s:.1f}s')
        for what, v in (('diagonal_abs', ed), ('tvd_abs', et),
                        ('relative_on_live_cells', erel),
                        ('global_pairmax_over_diagmax_minus_1', gr)):
            record(out, notion='relative_strong', n=14, q=q, value=v,
                   unit=_GATE_UNIT[what],
                   route=f'gate: {what}, (j,i) chain vs dense 2^n',
                   tolerance=_GATE_TOL(14)[what], cost_seconds=dt_s,
                   identification=IDENT, identification_range=IDENT_RANGE)
        _assert_gate(14, q, ed, et, erel)
    cap.check(tok)
    write(out, 'gate14')


#: The all-`h` sweep's sizes.  `n = 64` and `n = 100` are split off into
#: their own stages, but no longer for TIME: with the census memo shared
#: across the `h` sweep (`census_memo`) the whole ladder below is 3.7 s and
#: `n = 64` alone is 9.4 s, against 57 s before.  What splits them now is
#: MEMORY -- the peak live memo is 0.35 GiB at `n = 64` and 4.50 GiB at
#: `n = 100` (`peak_memo_bytes`), and running two of those in one process is
#: how a wall time becomes a swap measurement.
ARGMAX_SIZES = (8, 10, 12, 14, 16, 20, 24, 28, 32, 40, 48)

#: The depths `stage_argmax` RECORDS out of the `T = 1..smax` it computes.
#: `smax` is appended, so a shorter or longer window still records its own end.
#:
#: **These are chosen to meet the SAME-SIGN grid, and that is why `16, 24, 32`
#: are in it.**  The strong notions are a max over both sectors
#: (`crosssector.py`), the same-sign side is `phase13.json:addsweep` and its
#: `REPORT_T` is `(1,2,3,4,6,8,12,16,24,32,48,64,96)`.  The set recorded here
#: used to be `{1,2,4,8,12,20,smax}`, whose intersection with that is
#: `{1,2,4,8,12}` -- so the cross-sector step was checked only to `T = 12`
#: while the additive-strong depth series is quoted at **16-19 layers**
#: (`eps = 1e-2`) and **23-25 layers** (`eps = 1e-4`).  A claim recorded
#: entirely below the band it is used at is audit F59's defect, and it was
#: costing nothing to fix: `strong_notions` already returns every `T <= smax`
#: and only the recording loop was selecting.
REPORT_T = (1, 2, 4, 8, 12, 16, 20, 24, 32, 40)

#: The small-`h` sweep's sizes and its `h` window.  `HMAX = 6` is a RESTRICTED
#: max and every number it produces says so: it is `max over h <= 6`, not the
#: argmax, and the all-`h` stage is what establishes that the restriction is
#: not losing the answer at `n <= 64`.
MARGIN_SIZES = (16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768)
HMAX = 6


def argmax_seconds(n):
    """ Wall seconds for one all-`h` argmax sweep at `n`, `T <= 40`, `q = 2`,
    on the shared census memo.  A FITTED cost model, so it is quoted with what
    it was fitted to and with its residual, not as a fact.

    `9.36 * (n/64)**4.5`, from the measured ladder (load 2.4-6.7, no competing
    job, swap flat except where marked):

        n        32    48    64     80     88     96    100
        measured 0.50  2.67  9.36  25.54  39.10  61.63  76.75   s
        model    0.41  2.56  9.36  25.55  39.23  58.03  69.74   s
        ratio    1.22  1.04  1.00   1.00   1.00   1.06   1.10

    It runs low at the two largest sizes because the READOUT, not the build,
    starts to matter there (`curves` is 10.3 s of the 76.8 s at `n = 100`, and
    the `n = 100` measurement itself carries ~0.66 GB of swap-out); it runs
    high at `n = 32`, where fixed overhead dominates.  Both residuals are
    inside `budget.TOLERANCE_FACTOR` and are recorded rather than absorbed
    into a fudge factor.

    **Do not read this as the reach.**  Time is not what stops this sweep --
    see `peak_memo_bytes`.
    """
    return 9.36*(n/64.0)**4.5


def stage_argmax(sizes=ARGMAX_SIZES, q=2, smax=40, stage='argmax'):
    """ `argmax over h`, EXACTLY, per label, past the dense route's wall.

    Both notions, EVERY `h` from `0` to `n`, with tie counts over `h` and the
    label-count multiplier `C(n, n-h)` reported beside them.  This is the
    stage that turns the strong notions' label claim from a measurement into a
    computation: nothing here is restricted to a candidate set.

    Absolute gauge (`curves`), so the depth window is `smax = 40` and the
    numbers are comparable entry for entry with the dense gate.  `stage_margin`
    is the deep-depth companion and uses the deviation gauge.
    """
    tok = cap.predict(f'stab_chain: exact argmax over h, n={sizes}',
                      argmax_seconds(max(sizes)), ns=max(sizes))
    cap.predict_bytes(f'stab_chain: peak census memo, n={max(sizes)}',
                      peak_memo_bytes(max(sizes)), ns=max(sizes))
    out = []
    print(f'{"n":>5} {"T":>4} {"h*(rel)":>8} {"ties":>5} {"h*(add)":>8} '
          f'{"ties":>5} {"rel":>12} {"add":>12} {"d1/d2":>12} {"s":>6}')
    for n in sizes:
        t0 = time.time()
        rel, add, ar, aa, tr, ta, D, V, at_r, at_a = strong_notions(n, q, smax)
        dt_s = round(time.time() - t0, 3)
        for T in sorted({t for t in REPORT_T if t <= smax} | {smax}):
            k = T - 1
            marg = D[1][k]/D[2][k] if D[2][k] > 0 else float('inf')
            print(f'{n:5d} {T:4d} {ar[k]:8d} {tr[k]:5d} {aa[k]:8d} {ta[k]:5d} '
                  f'{rel[k]:12.4e} {add[k]:12.4e} {marg:12.4f} '
                  f'{dt_s if T == 1 else 0:6.2f}')
            record(out, notion='relative_strong', n=n, q=q, T=T, value=rel[k],
                   unit='relative error, max over label pairs',
                   eps_unit='relative error',
                   route='exact (j,i) chain, max over ALL h', tolerance=tr[k],
                   cost_seconds=dt_s, identification=IDENT,
                   identification_range=IDENT_RANGE)
            record(out, notion='relative_strong', n=n, q=q, T=T, value=ar[k],
                   unit='Pauli support h of the argmax', eps_unit=None,
                   route='exact (j,i) chain, argmax over ALL h',
                   tolerance=f'{tr[k]} h-values, {comb(n, n - ar[k])} labels',
                   identification=IDENT, identification_range=IDENT_RANGE)
            record(out, notion='additive_strong', n=n, q=q, T=T, value=add[k],
                   unit='2 max_b TVD = diamond distance (prop:add)',
                   eps_unit='2 max_b TVD',
                   route='exact (j,i) chain, max over ALL h', tolerance=ta[k],
                   cost_seconds=dt_s, identification=IDENT,
                   identification_range=IDENT_RANGE)
            record(out, notion='additive_strong', n=n, q=q, T=T, value=aa[k],
                   unit='Pauli support h of the argmax', eps_unit=None,
                   route='exact (j,i) chain, argmax over ALL h',
                   tolerance=f'{ta[k]} h-values, {comb(n, n - aa[k])} labels',
                   identification=IDENT, identification_range=IDENT_RANGE)
            record(out, notion='relative_strong', n=n, q=q, T=T, value=marg,
                   unit='margin d(h=1)/d(h=2), per-LABEL diagonal deviations',
                   eps_unit=None, route='exact (j,i) chain',
                   identification=IDENT, identification_range=IDENT_RANGE)
        sat = int(np.max(np.nonzero(ta > 1)[0]) + 1) if (ta > 1).any() else 0
        record(out, notion='additive_strong', n=n, q=q, T=sat, value=sat,
               unit='layers: the deepest T at which the additive max is a TIE '
               'over h (TVD saturated at 1); above it the argmax is a finding',
               route='exact (j,i) chain, all h', tolerance=int(ta[sat - 1])
               if sat else 1, identification=IDENT,
               identification_range=IDENT_RANGE)
        if not (at_r.all() and at_a.all()):
            raise AssertionError(
                f'h = 1 does not attain the max at n={n}: relative fails at '
                f'T={1 + np.flatnonzero(~at_r)[:5]}, additive at '
                f'T={1 + np.flatnonzero(~at_a)[:5]}. The whole strong-notion '
                f'series in this family propagates the weight-one mixed '
                f'Pauli; a different h is a different Koenigs distance and a '
                f'different exponent, not a worse constant '
                f'(extremal_row.py).')
    cap.check(tok)
    write(out, stage)


#: The deep all-`h` sweep.  Smaller in `n` than `ARGMAX_SIZES` and deeper in
#: `T`, because `PATTERN.md` 2.2 records the dominant-label claim failing at
#: the LATE end in the calibration family, and this family reads
#: `relative_strong` at `T = 191..1545` against a claim previously verified at
#: `T <= 12`.
#:
#: **THE TWO STAGES NOW HAVE DIFFERENT WALLS, AND THIS ONE IS THE BINDING
#: ONE.**  `stage_argmax` is `T <= 40` and its cost is the build, which the
#: shared census memo made ~6x cheaper; it reaches `n = 100` in 70.5 s.  This
#: stage is `T = 4n`, so its readout cost grows like `n^6` -- one power of `n`
#: from the depth window on top of the `n^5` of `sum_h states^2` -- and the
#: readout OVERTAKES the build between `n = 80` and `n = 100`:
#:
#:      n      build   deep readout   total    peak RSS
#:      80     22.3 s      11.3 s     34.3 s   1.87 GiB   (recorded here)
#:     100     63.6 s      63.9 s    131.3 s   4.52 GiB   **over the cap**
#:
#: So the exhaustive-in-`h`-AND-deep claim stops at `n = 80` here and `n = 96`
#: is the largest size the cap admits (~101 s, modelled, NOT run).  `n = 100`
#: needs the sweep split into two scripts at `h = n/2` -- each half shares its
#: own memo, each is ~70 s, and the peak memory is unchanged because it sits
#: at `h = n/2` either way.  Chaining short scripts is the sanctioned move;
#: raising the cap is not.
DEEP_ARGMAX_SIZES = (8, 12, 16, 24, 32, 48, 64, 80)


def stage_deep(sizes=DEEP_ARGMAX_SIZES, q=2, hmax=None):
    """ The all-`h` argmax DEEP IN DEPTH -- to `T = 4n`, both notions.

    `stage_argmax` is exhaustive in the label and shallow in depth
    (`T <= 40`, absolute gauge, so it stays entry-for-entry comparable with
    the dense gate).  This one is exhaustive in the label AND deep, in the two
    deviation gauges, which is the half that retires the `T` extrapolation:
    `relative_strong` is quoted at `T = 191..1545` and `additive_strong` at
    `T ~ 100`, against a label claim previously verified at `T <= 12`.

    Reports, per `n`: whether `h = 1` attains BOTH maxima at EVERY depth
    `1..4n`, the depth at which the additive max stops being a saturated tie,
    and the margin at the deepest depth.
    """
    # build ~ argmax_seconds (same shared memo) + a deep readout that grows
    # like n^6: measured 11.3 s at n=80 for T=320, all h.
    tok = cap.predict(f'stab_chain: deep all-h argmax to n={max(sizes)}, '
                      f'T=4n',
                      1.4*argmax_seconds(max(sizes))
                      + 11.3*(max(sizes)/80.0)**6, ns=max(sizes))
    cap.predict_bytes(f'stab_chain: peak census memo, n={max(sizes)}',
                      peak_memo_bytes(max(sizes)), ns=max(sizes))
    out = []
    print(f'{"n":>4} {"T max":>6} {"h=1 attains rel?":>17} '
          f'{"h=1 attains add?":>17} {"add tied to T":>14} '
          f'{"d1/d2 @Tmax":>13} {"floors":>7} {"s":>6}')
    for n in sizes:
        smax = 4*n
        hs = list(range(1, (hmax or n) + 1))
        t0 = time.time()
        Ld, Lt, fl = {}, {}, {}
        mem = census_memo(n)                 # shared across the ascending h
        for h in hs:
            M = layer_matrix(n, h, q, 'recursive', memo=mem)
            Ld[h], _ = diagonal_curve(n, h, q, smax, M=M)
            Lt[h], fl[h] = tvd_log_curve(n, h, q, smax, M=M)
            mem.retire(h)
            del M
        A = np.stack([Ld[h] for h in hs])
        B = np.stack([Lt[h] for h in hs])
        # log-space ties: `1e-12` in log10 is `2.3e-12` relative, the same
        # tolerance the linear-gauge tie counts use.
        atr = A[0] >= A.max(axis=0) - 1e-12
        ata = B[0] >= B.max(axis=0) - 1e-12
        # The TIE SET, not the bare argmax: at shallow depth many `h` have
        # `TVD = 1` to 16 digits and `argmax` then reports index order as a
        # finding (`PATTERN.md` 2.1).  `sat` is the deepest depth at which the
        # additive max is still a tie; above it the argmax is a finding.
        nta = (B >= B.max(axis=0) - 1e-12).sum(axis=0)
        sat = int(np.max(np.flatnonzero(nta > 1)) + 1) if (nta > 1).any() else 0
        marg = 10.0**(Ld[1][-1] - Ld[2][-1])
        anyfloor = {h: v for h, v in fl.items() if v is not None}
        dt_s = round(time.time() - t0, 3)
        print(f'{n:4d} {smax:6d} {str(bool(atr.all())):>17} '
              f'{str(bool(ata.all())):>17} {sat:14d} {marg:13.4f} '
              f'{len(anyfloor):7d} {dt_s:6.2f}')
        for what, v, unit in (
                ('relative_h1_attains_every_depth', float(atr.all()),
                 f'1 iff h=1 attains the relative max at every T=1..{smax}'),
                ('additive_h1_attains_every_depth', float(ata.all()),
                 f'1 iff h=1 attains the additive max at every T=1..{smax}'),
                ('additive_max_tied_to_depth', float(sat),
                 'layers: deepest T at which the additive max is a TIE over h '
                 '(TVD saturated at 1); above it the argmax is a finding'),
                ('margin_at_Tmax', float(marg),
                 f'd(h=1)/d(h=2) at T={smax}, per-LABEL diagonals'),
                ('h_with_observed_tvd_floor', float(len(anyfloor)),
                 'count of h for which tvd_log_curve returned a non-None '
                 'floored_from. NAMED FOR MORE THAN IT MEASURES (audit, '
                 '2026-08-31): the detector latches on the FIRST T with '
                 'sum|w| non-decreasing, and at shallow depth that is the '
                 'SATURATION PLATEAU (sum|w| = 2.000... to 16 digits while '
                 'the row is still unmixed), not the round-off floor. The '
                 'plateau lengthens with n -- h=1 trips it at T=2 (n=48), '
                 'T=2,3 (n=64), T=2,3,4 (n=80) -- which is the whole of the '
                 'recorded 2 -> 4 -> 80 jump, and h=1 descends to '
                 'log10 TVD = -116 at T=320 regardless. Because it latches, '
                 'a plateau hit also HIDES any genuine late floor. Read this '
                 'count as an upper bound dominated by plateau length until '
                 'the detector is re-pointed; the h=1 claim rests on the '
                 'attains-columns, which are unaffected')):
            record(out, notion='relative_strong', n=n, q=q, T=smax, value=v,
                   unit=unit, route=f'exact (j,i) chain, ALL h, deviation '
                   f'gauges, T=1..{smax}', cost_seconds=dt_s,
                   tolerance=1e-12, identification=IDENT,
                   identification_range=IDENT_RANGE)
        if not (atr.all() and ata.all()):
            raise AssertionError(
                f'h = 1 stops attaining the max at n={n}: relative first '
                f'fails at T={1 + np.flatnonzero(~atr)[:3]}, additive at '
                f'T={1 + np.flatnonzero(~ata)[:3]}, window T=1..{smax}. '
                f'PATTERN.md 2.2 records exactly this -- the dominant-label '
                f'claim failing at the LATE end -- so this is the branch it '
                f'warns about, not a numerical accident.')
    cap.check(tok)
    write(out, 'deep')


def stage_argmax64(q=2, smax=40):
    """ The all-`h` argmax at `n = 64`, alone.

    Was 57 s of the cap on the per-`h` memo; **9.4 s** on the shared one
    (`census_memo`), same numbers to the bit.
    """
    stage_argmax(sizes=(64,), q=q, smax=smax, stage='argmax64')


def stage_argmax_contiguous(n, q=2, smax=40):
    """ One all-`h` argmax sweep at `n = 80`, `88` or `96`, each alone.

    WHY THESE THREE, AND WHY ONE PER PROCESS.  `stage_argmax100` had already
    carried the exhaustive claim to `n = 100`, but the ADDITIVE/MEASURABLE
    STRONG depth series is plotted at `..., 48, 64, 96, 128, ...`, so `100` is
    not a drawable size and the figure's solid markers stopped at `64` while
    the claim reached `100`.  `96` is the largest plotted size the sweep can
    reach at all -- `peak_memo_bytes(104) = 8.6 GiB` is refused against the
    8.0 GiB ceiling -- so this is a wall, not a choice.  `80` and `88` are not
    plotted and are run anyway, because a claim verified at
    `64, 80, 88, 96, 100` is contiguous in the family's grid while one
    verified at `64` and `100` has a hole in it that no figure would show.

    One size per process for the reason `stage_argmax100` gives: the peak live
    census memo is at `h = n/2` and is 1.25 / 2.16 / 3.56 GiB here, so two of
    them in one process turns a wall time into a swap measurement.  Measured,
    `q = 2`, `T <= 40`, shared census memo:

        n            80      88      96
        seconds   25.5    39.1    61.6      (all inside the 120 s cap)
        peak memo  1.249   2.157   3.557 GiB

    This is the SHALLOW sweep, `T <= 40`, which is the one that licenses the
    additive/measurable-strong series (their depths are ~26 layers at these
    `n`).  `relative_strong` needs `T ~ 1.5n` and is licensed only by
    `stage_deep`, which is at `n = 80` and goes over the cap at `100`; it is
    deliberately not touched here (auditor SF12).
    """
    if n not in (80, 88, 96):
        raise ValueError(
            f'n={n} is not one of the three contiguity sizes. 104 and above '
            f'are refused by peak_memo_bytes against the memory ceiling, and '
            f'a size below 80 already has a stage.')
    stage_argmax(sizes=(n,), q=q, smax=smax, stage=f'argmax{n}')


def stage_argmax80(q=2, smax=40):
    """ `n = 80` alone: 25.5 s, 1.249 GiB peak memo. """
    stage_argmax_contiguous(80, q=q, smax=smax)


def stage_argmax88(q=2, smax=40):
    """ `n = 88` alone: 39.1 s, 2.157 GiB peak memo. """
    stage_argmax_contiguous(88, q=q, smax=smax)


def stage_argmax96(q=2, smax=40):
    """ `n = 96` alone: 61.6 s, 3.557 GiB peak memo.  The largest PLOTTED size
    the all-`h` sweep can reach -- `n = 104` is refused on memory. """
    stage_argmax_contiguous(96, q=q, smax=smax)


def stage_argmax100(q=2, smax=40):
    """ The all-`h` argmax at `n = 100`, alone: **76.8 s of the 120 s cap,
    and 4.83 GiB of RSS.**  Time is not what binds here; memory is.

    Measured, `q = 2`, shared census memo, `T <= 40`, load 3.6-6.7, no
    competing job:

        n         64      80      88      96     100
        seconds   9.36   25.54   39.10   61.63   76.75
        peak memo (GiB)  0.351 / 1.249 / 2.157 / 3.557 / **4.502**
        peak RSS  (GiB)  0.742 / 1.803 / 2.834 / 3.822 / **4.825**

    The peak is the census memo's live set at `h = n/2`, which grows like
    `n^6` (`n -> n+16` is ~2.3x) and is **the same set the per-`h` route
    already had to hold**: sharing did not buy the reach and did not cost it.
    On the machine this was measured on -- 24 GiB physical, ~4.3 GiB
    available mid-session, 0.5 GB of free swap -- the `n = 100` run pushed
    ~0.66 GB out to swap, so the 76.75 s is a slight over-read of a clean
    number and `n = 112` (14.97 GiB of memo terms, ~9 GiB live) is out of
    reach by memory while still being well inside the time cap.

    **So the wall above `n = 100` is MEMORY at `h = n/2`, not the cap.**
    `predict_bytes` refuses before allocating rather than swapping, because a
    wall time measured past the ceiling is a measurement of the swap.
    """
    stage_argmax(sizes=(100,), q=q, smax=smax, stage='argmax100')


def stage_margin1024(q=2, hmax=HMAX):
    """ `n = 1024` alone: 91 s of the 120 s cap at `T <= 3276`. """
    stage_margin(sizes=(1024,), q=q, hmax=hmax, stage='margin1024')


def stage_margin(sizes=MARGIN_SIZES, q=2, hmax=HMAX, depths=None,
                 stage='margin'):
    """ The margin `d(h=1)/d(h=2)` and the RESTRICTED max over `h <= hmax`,
    deep in depth and out to `n = 1024`, in the deviation gauge.

    **This is a max over `h <= 6`, not an argmax over `h`.**  Every record says
    so in `route`.  `stage_argmax` is what shows the restriction loses nothing
    at `n <= 64`; past that the restriction is an assumption and is labelled
    one.

    **The margin is NOT flat in depth at small `n`, and the plateau is BELOW
    the peak.**  Measured, `q = 2`: it rises to a maximum near `T = 8..12` and
    falls to an asymptote -- `12.6 -> 11.94` at `n = 8`, `31.0 -> 24.02` at
    `n = 12`, `46.2 -> 37.18` at `n = 14`, `66.7 -> 56.89` at `n = 16`, and
    flat to 4 digits from about `n = 24`.  So a margin quoted at `T ~ 8` is
    the peak, not the plateau, and the number a claim should rest on is the
    MINIMUM over the depth window.  Both are recorded.
    """
    tok = cap.predict(f'stab_chain: margins to n={max(sizes)}, h<={hmax}',
                      70.0 if max(sizes) <= 768 else 100.0, ns=max(sizes))
    out = []
    print(f'{"n":>6} {"T*":>6} {"min d1/d2":>12} {"at T":>6} {"plateau":>12} '
          f'{"min d1/d3":>12} {"h* (h<=%d)" % hmax:>11} {"s":>6}')
    for n in sizes:
        smax = int(depths) if depths else max(60, int(3.2*n))
        t0 = time.time()
        L = {}
        for h in range(1, hmax + 1):
            L[h], _ = diagonal_curve(n, h, q, smax, 'weight_chain')
        A = np.stack([L[h] for h in range(1, hmax + 1)])
        arg = 1 + A.argmax(axis=0)
        m12 = 10.0**(L[1] - L[2])
        m13 = 10.0**(L[1] - L[3])
        k = int(np.argmin(m12))
        dt_s = round(time.time() - t0, 3)
        print(f'{n:6d} {smax:6d} {m12[k]:12.4f} {k+1:6d} {m12[-1]:12.4f} '
              f'{m13.min():12.4e} {sorted(set(arg.tolist()))!s:>11} {dt_s:6.2f}')
        if set(arg.tolist()) != {1}:
            raise AssertionError(
                f'h = 1 is not the restricted argmax over h <= {hmax} at '
                f'n={n}: {sorted(set(arg.tolist()))}')
        for what, v, unit in (
                ('margin_min', float(m12[k]),
                 'min over T of d(h=1)/d(h=2), per-LABEL diagonals'),
                ('margin_argmin_T', float(k + 1), 'layers'),
                ('margin_plateau', float(m12[-1]),
                 f'd(h=1)/d(h=2) at T = {smax}, per-LABEL diagonals'),
                ('margin_h3_min', float(m13.min()),
                 'min over T of d(h=1)/d(h=3), per-LABEL diagonals')):
            record(out, notion='relative_strong', n=n, q=q, T=smax, value=v,
                   unit=unit, route=f'exact (j,i) chain, h <= {hmax} '
                   f'(RESTRICTED max, not an argmax over all h)',
                   cost_seconds=dt_s, identification=IDENT,
                   identification_range=IDENT_RANGE)
    cap.check(tok)
    write(out, stage)


def stage_corrupt(n=8, q=2, depths=(1, 2, 4, 8, 12)):
    """ Feed the gate five deliberate corruptions and record what each one
    moves -- `PATTERN.md` 0.8 item 4, `CONVENTIONS.md` "a gate never shown to
    fail".

    **The blind cells are the point, not the firing ones.**  A corruption that
    moves the TVD and leaves the diagonal at `0.0` is `PATTERN.md` 0.6 item 1's
    diagonal blindness measured on this route, and a corruption that moves
    nothing at all is a statement about which quantities this chain's readouts
    can see -- both belong in the record.
    """
    global _CORRUPT
    # 0.05 s measured.  Predicting 1.0 s put this exactly ON
    # `budget.NOISE_SECONDS`, so `check` judged the ratio and reported a
    # COST MODEL MISS on a 50 ms stage -- a guard crying wolf where it has
    # nothing to guard.  0.5 s keeps it under the noise floor.
    tok = cap.predict('stab_chain: five corruptions at n=8', 0.5, ns=n)
    out = []
    print(f'{"corruption":>26} {"abs diag":>10} {"abs tvd":>10} '
          f'{"fires?":>7}')
    for c in ('none',) + CORRUPTIONS:
        _CORRUPT = None if c == 'none' else c
        t0 = time.time()
        try:
            ed, et, erel, table, gram = gate_dense(n, q, depths)
            fired = ed > _GATE_TOL(n)['diagonal_abs'] or \
                et > _GATE_TOL(n)['tvd_abs']
        except AssertionError as e:
            ed = et = float('nan')
            fired = True
            print(f'{c:>26} raised: {str(e)[:60]}')
        finally:
            _CORRUPT = None
        dt_s = round(time.time() - t0, 3)
        print(f'{c:>26} {ed:10.2e} {et:10.2e} {str(fired):>7}')
        record(out, notion='relative_strong', n=n, q=q, value=ed,
               unit=_GATE_UNIT['diagonal_abs'], route=f'corruption {c!r}',
               tolerance=_GATE_TOL(n)['diagonal_abs'], cost_seconds=dt_s,
               status='[V]', identification='deliberate corruption control')
        record(out, notion='additive_strong', n=n, q=q, value=et,
               unit=_GATE_UNIT['tvd_abs'], route=f'corruption {c!r}',
               tolerance=_GATE_TOL(n)['tvd_abs'], cost_seconds=dt_s,
               status='[V]', identification='deliberate corruption control')
        if c != 'none' and not fired:
            print(f'    ^ BLIND: this gate cannot see {c!r}. Recorded as a '
                  f'measured limit of the gate, not as a pass.')
    cap.check(tok)
    write(out, 'corrupt')


STAGES = {'gate': stage_gate, 'gate14': stage_gate14,
          'argmax': stage_argmax, 'argmax64': stage_argmax64,
          'argmax80': stage_argmax80, 'argmax88': stage_argmax88,
          'argmax96': stage_argmax96, 'argmax100': stage_argmax100,
          'margin': stage_margin, 'margin1024': stage_margin1024,
          'deep': stage_deep, 'corrupt': stage_corrupt}

if __name__ == '__main__':
    sys.setrecursionlimit(20000)
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: stab_chain.py <{"|".join(STAGES)}>')
    cap.hard_cap()
    STAGES[sys.argv[1]]()
