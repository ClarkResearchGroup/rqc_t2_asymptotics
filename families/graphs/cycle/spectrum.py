#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The cycle's same-sign spectrum in closed form: two free-fermion rings, one
periodic and one antiperiodic.

WHAT IS CLAIMED.  Every one of the `2^n` eigenvalues of the same-sign layer
kernel is

    lambda(W)  =  1 - sum_{k in W} eps_k ,      |W| EVEN,
    eps_k      =  [1 + 2c cos(theta_k)] / n ,   c = q/(q^2 + 1),

with the `n` momenta `theta_k` taken from ONE of two sets, one per parity block
of the Hamming weight `|a|`:

    periodic      theta_k = 2 pi k / n           k = 0 .. n-1
    antiperiodic  theta_k = (2k + 1) pi / n      k = 0 .. n-1

and the assignment is `parity p gets antiperiodic iff p == n (mod 2)`.  `W` is
the set of EXCITED modes -- domain walls -- and `|W|` is even because a wall on
a ring has no end to fall off, which is the whole difference from `graphs/path`.
`sum_k eps_k = 1` for both boundary conditions, so `W = {}` gives the unit
eigenvalue and each block carries exactly one: the same-sign kernel has unit
multiplicity 2, as `PATTERN.md` section A G2 requires.

VERIFIED, not conjectured: `stage_spectrum` compares this against the dense
`2^n` route eigenvalue by eigenvalue.  Range `n = 4..12`, `q = 2, 3`, both
parity blocks, worst absolute deviation `7.1e-15` (at `n = 12`, and it grows
like the size of the object, not like a defect).

WHY THE ODD-`n` FORM IS NOT THE OBVIOUS ONE, recorded because the obvious one
was tried first and failed by `2e-2` to `7e-2` -- which is a wrong answer, not a
numerical one.  Writing the same statement over the OCCUPIED set `S` (with
`lambda = sum_{k in S} eps_k`) needs `|S| == n (mod 2)`, so "even-cardinality
subset sums" is right at even `n` and wrong at odd `n`.  Over `W = S^c` the
condition is `|W|` even at every `n`, which is also the form in which it is a
statement about walls.  The two are the same identity and only one of them is
uniform in `n`.

WHAT THIS REPLACES.  `working_notes.md` records three properties of
`graphs/path` measured FALSE here -- parity blocks not isospectral, "the
free-fermion subset-sum spectrum fails", multiplicities not all even.  All three
were correct measurements and all three are explained by this one structure
rather than refuting it:

  * the blocks are not isospectral because they are DIFFERENT boundary
    conditions on the same ring;
  * the full same-sign spectrum is not a subset-sum family because it is the
    UNION of two of them, over two different level sets;
  * multiplicities are not all even because the periodic set contains the
    non-degenerate momenta `theta = 0` and (at even `n`) `theta = pi`, whose
    excitations are unpaired.

So `graphs/path` machinery still does not import -- but the refutation was of
the path's PARAMETERS, not of the free-fermion picture.

CONSEQUENCES IN CLOSED FORM (see `lambda_1`, `lambda_2`, `g_out_1`).  The
dominant block is always parity 0, because the modes nearest `theta = pi` are
`pi +- pi/n`, which are odd multiples of `pi/n` at even `n` (antiperiodic, and
`0 == n mod 2`) and even multiples at odd `n` (periodic, and `0 != n mod 2`).
Hence, for every `n >= 4` and every `q`,

    lambda_1 = 1 - 2 [1 - 2c cos(pi/n)] / n            (multiplicity 1)
    lambda_2 = 1 - [1 - 2c cos(pi/n)]/n
                 - [1 - 2c cos(3 pi/n)]/n              (multiplicity 4)

**`graphs/path` removes ONE wall mode and the cycle removes TWO.**  That is the
whole of the ~1.8x gap ratio measured against `graphs/path`: with
`1 - lambda_1(path, N) = [1 - 2c cos(pi/N)]/(N-1)`, the ratio is exactly
`2(N-1)/N`, which is `1.8` at `N = 10`.  An exact consequence, not a
coincidence, and it is the "walls come in even numbers" mechanism showing up as
a number.

By the sector similarity (`PATTERN.md` section A G2) the mixed sector has the
identical spectrum with identical multiplicities, so everything here is
`spectral_gap_strong` as well as `spectral_gap_weak`.

WHAT THIS DOES NOT GIVE.  Eigenvectors, and therefore amplitudes.  The levels
are a spectrum; `PATTERN.md` section 0.3's warning that an `L2`-accurate
eigenvector cannot certify a pointwise amplitude is untouched by any of this.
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
from shared import notions as N                                    # noqa: E402
from shared import budget as cap                                   # noqa: E402
from families.graphs.cycle import ensemble                         # noqa: E402


#: Same multiple, same floor, as `phase0.py`.  Quoting one tolerance in two
#: places is the point (`PATTERN.md` Phase 0).
TOL_MULTIPLE = 64.0


def tol(n):
    return TOL_MULTIPLE*N.row_functional_floor(n)


#: THE DEGENERACY TOLERANCE FOR THIS FAMILY, and what it is measured against.
#:
#: The gap below which two levels are ONE eigenspace rather than two.  It lives
#: here, in the spectral module, because two consumers need the same number and
#: two copies of a tolerance drift: `relative_strong.close_multiplet` (a cut
#: must be a union of COMPLETE eigenspaces, `lem:orbitamp`) and
#: `stage_top_multiplicity` below (the `r = 1` cuts every other file on this
#: family takes).
#:
#: ABSOLUTE, and the scale it is absolute against is the symmetrised kernel's
#: spectral radius, which is exactly `1` here -- the kernel is row-stochastic,
#: so `lambda_0 = 1` at every `n` and `q` and no rescale is needed to read the
#: same number as a relative tolerance.
#:
#: SIZED FROM BOTH SIDES, measured on this family:
#:   * the split `eigh` puts INSIDE a genuine multiplet is `<= 8.9e-16` (mixed
#:     sector, `n = 6..12`, `q = 2, 3`: the momentum `+-k` doublets come back
#:     separated by that much and no more), so `1e-10` sits ~5 decades ABOVE
#:     the noise it must not read as a level;
#:   * the smallest GENUINE gap at the top is `3.6e-3` (same-sign dominant
#:     block, `n = 16`, `q = 5`) and it closes like `n^-2` in block and `n^-3`
#:     across blocks, so `1e-10` sits ~7 decades BELOW the gap it must not read
#:     as a degeneracy, with ~4 decades still in hand at `n = 100`.
#: Re-measure both sides before carrying this to another family or sector.
DEGEN_TOL = 1e-10


def close_multiplet(w_desc, r, tol_=DEGEN_TOL):
    """ The smallest `r' >= r` whose cut falls BETWEEN two distinct levels.

    `w_desc` is a spectrum in DESCENDING order with the unit eigenvalue at
    index 0, so `r` counts non-unit modes and the cut sits between `w_desc[r]`
    and `w_desc[r+1]`.  Raises rather than returning a rank if the multiplet
    runs off the end of the supplied spectrum: an unclosable cut is not a
    smaller problem than a cut inside a multiplet.
    """
    if r < 1:
        raise ValueError(f'rank must be >= 1, got {r}')
    rr = int(r)
    while rr + 1 < len(w_desc) and w_desc[rr] - w_desc[rr + 1] <= tol_:
        rr += 1
    if rr + 1 >= len(w_desc):
        raise AssertionError(f'no closed cut at or below r={r}: the multiplet '
                             f'runs to the end of the supplied spectrum')
    return rr


# ------------------------------------------------------------- the closed form
def levels(n, q, bc):
    """ The `n` free-fermion levels `eps_k` for one boundary condition. """
    if bc not in ('periodic', 'antiperiodic'):
        raise ValueError(f'{bc!r} is not a boundary condition on the ring')
    if n < 3:
        raise ValueError('a ring needs n >= 3')
    c = q/(q*q + 1.0)
    k = np.arange(n)
    theta = 2*np.pi*k/n if bc == 'periodic' else (2*k + 1)*np.pi/n
    return (1.0 + 2*c*np.cos(theta))/n


def boundary_condition(n, parity):
    """ Which ring the parity block of `|a|` is: `p` gets antiperiodic iff
    `p == n (mod 2)`.

    MEASURED, not derived here.  It flips with the parity of `n` because
    complementing a character `x -> x XOR 1...1` preserves the wall set and
    flips `|x|` exactly when `n` is odd, so the pair `{x, xbar}` sits inside one
    parity block at even `n` and straddles the two at odd `n`.  That sentence is
    an explanation offered, not a proof; the assignment is what is verified.
    """
    if parity not in (0, 1):
        raise ValueError('the same-sign sector has one block per parity')
    return 'antiperiodic' if (parity - n) % 2 == 0 else 'periodic'


def block_spectrum_closed_form(n, q, parity):
    """ All `2^(n-1)` eigenvalues of one parity block, descending. """
    eps = levels(n, q, boundary_condition(n, parity))
    out = []
    for r in range(0, n + 1, 2):                  # |W| even -- walls pair up
        for W in itertools.combinations(range(n), r):
            out.append(1.0 - eps[list(W)].sum())
    return np.sort(np.array(out))[::-1]


def lambda_1(n, q):
    """ The same-sign subdominant eigenvalue, in class, max over parity blocks.

    `PATTERN.md` section 0.6 item 7's indexing: `lambda_0 = 1` is the Haar mode
    and this is `lambda_1`, the SUBDOMINANT one, which a Markov textbook calls
    `lambda_2`.  Multiplicity 1.
    """
    c = q/(q*q + 1.0)
    return 1.0 - 2*(1.0 - 2*c*np.cos(np.pi/n))/n


def lambda_2(n, q):
    """ The next eigenvalue down, within the same (parity 0) block.
    Multiplicity 4: two ways to pick the `pi +- pi/n` mode times two for
    `pi +- 3 pi/n`. """
    c = q/(q*q + 1.0)
    return 1.0 - ((1.0 - 2*c*np.cos(np.pi/n))
                  + (1.0 - 2*c*np.cos(3*np.pi/n)))/n


def g_out_1(n, q):
    """ `1 - lambda_2/lambda_1` -- the number every other notion's rank step
    needs (`PATTERN.md` section A G3).

    DECAYS LIKE `n^-3`: the leading term is `8 pi^2 c / n^3`.  See
    `stage_gout`, which is the step that records this as measured rather than
    asserted, and `theory.tex` for what it costs the playbook.
    """
    return 1.0 - lambda_2(n, q)/lambda_1(n, q)


# ------------------------------------------------------- the dense `2^n` gate
def dense_kernel(n, q, sector, gatesets=None):
    """ `K` for one layer via `shared.kernels.apply_layer`, ROW convention:
    `K[b, a]`, row `b` a probability vector.  Same construction as
    `phase0.production_kernel` at depth 1 and deliberately not imported from it
    -- this file gates a closed form, and the thing it gates against should be
    written out where it can be read. """
    gatesets = ensemble.layers(n) if gatesets is None else gatesets
    Nl = 1 << n
    S = np.zeros((2,)*n + (Nl,))
    for b in range(Nl):
        S[tuple((b >> (n - 1 - s)) & 1 for s in range(n)) + (b,)] = 1.0
    S = K.apply_layer(S, gatesets, q, sector)
    out = np.zeros((Nl, Nl))
    for a in range(Nl):
        out[:, a] = S[tuple((a >> (n - 1 - s)) & 1 for s in range(n))]
    return out


def block_spectrum_dense(n, q, parity, gatesets=None):
    """ The same eigenvalues from the dense route, plus the leakage residual.

    Symmetrised FROM THE KERNEL, never from `pi` (`PATTERN.md` section 2.5):
    `sqrt(K_ij K_ji)` is a geometric mean of two probabilities each known to
    full relative accuracy and cannot overflow, where `sqrt(pi_i/pi_j) K_ij`
    multiplies entries by ratios that are `e^O(n)`.  The sign is carried
    separately because the same-sign kernel's entries are non-negative but the
    guard should not depend on that.

    `leak` is the positive gate on the parity decomposition: if the block is not
    closed, every eigenvalue below is a number about the wrong object.
    """
    Kf = dense_kernel(n, q, 'same', gatesets)
    idx = np.where((np.bitwise_count(np.arange(1 << n, dtype=np.int64)) & 1)
                   == parity)[0]
    B = Kf[np.ix_(idx, idx)]
    leak = float(np.abs(np.delete(Kf[idx, :], idx, axis=1)).max())
    Sm = np.sign(B)*np.sqrt(np.maximum(B*B.T, 0.0))
    ev = np.linalg.eigvalsh((Sm + Sm.T)/2)
    return np.sort(ev)[::-1], leak


# ------------------------------------------------------------------- stages
#: Dense build is `O(|E| 4^n)` in time and `O(4^n)` in memory: 134 MB for the
#: kernel at n=12 and roughly 4x that live inside `apply_layer`, measured 4.0 s
#: per (n, q, sector).  n=13 would be 0.5 GB resident and ~2 GB live, which is
#: above measured availability on this box -- so the GATE stops at 12 and the
#: closed form is what goes past it.
NS = tuple(range(4, 13))
QS = (2, 3)


def stage_spectrum(ns=NS, qs=QS, verbose=True):
    """ Phase 1 gate: the closed form against the dense route, eigenvalue by
    eigenvalue, both parity blocks. """
    rows = []
    for q in qs:
        for n in ns:
            for parity in (0, 1):
                ex, leak = block_spectrum_dense(n, q, parity)
                pred = block_spectrum_closed_form(n, q, parity)
                d = float(np.abs(pred - ex).max())
                rows.append(dict(n=n, q=q, parity=parity,
                                 bc=boundary_condition(n, parity),
                                 maxdiff=d, leak=leak, tol=tol(n),
                                 passed=bool(d < tol(n) and leak < tol(n))))
                if verbose:
                    r = rows[-1]
                    print(f'  q={q} n={n:>2} parity={parity} '
                          f'{r["bc"]:>12}: |closed form - dense| = '
                          f'{d:.2e}  leak {leak:.1e}  '
                          f'{"ok" if r["passed"] else "FAIL"}')
    return rows


def stage_teeth(verbose=True):
    """ `PATTERN.md` rule 15: break the gate on purpose.

    Three corruptions, each a thing somebody would actually write:

      * `wrong_bc` -- swap the two parity blocks' boundary conditions.  This is
        the corruption the odd-`n` failure already demonstrated in the wild, and
        it is the one that matters: both assignments give a plausible spectrum
        of the right size with the right trace-like sum.
      * `occupied_parity` -- read the cardinality condition off the OCCUPIED set
        instead of the excited set (`|S|` even rather than `|W|` even).  Inert
        at even `n` BY CONSTRUCTION, which is exactly why it is here: a gate run
        only at even `n` would certify a rule that is wrong at every odd `n`.
      * `dropped_wraparound` -- the dense side built on `graphs/path`'s edge
        list.  The closed form is unchanged, so this asks whether the closed
        form can tell the two families apart at all.
    """
    rows = []
    for q in (2,):
        for n in (4, 5, 6, 7, 8):
            for parity in (0, 1):
                ex, _ = block_spectrum_dense(n, q, parity)
                base = float(np.abs(block_spectrum_closed_form(n, q, parity)
                                    - ex).max())

                other = ('periodic' if boundary_condition(n, parity)
                         == 'antiperiodic' else 'antiperiodic')
                eps = levels(n, q, other)
                swapped = np.sort(np.array(
                    [1.0 - eps[list(W)].sum()
                     for r in range(0, n + 1, 2)
                     for W in itertools.combinations(range(n), r)]))[::-1]
                d_bc = float(np.abs(swapped - ex).max())

                eps = levels(n, q, boundary_condition(n, parity))
                occ = np.sort(np.array(
                    [eps[list(S)].sum()
                     for r in range(0, n + 1, 2)
                     for S in itertools.combinations(range(n), r)]))[::-1]
                d_occ = float(np.abs(occ - ex).max())

                ex_p, _ = block_spectrum_dense(
                    n, q, parity, [[(i, i + 1)] for i in range(n - 1)])
                d_path = float(np.abs(
                    block_spectrum_closed_form(n, q, parity) - ex_p).max())

                rows.append(dict(n=n, q=q, parity=parity, baseline=base,
                                 wrong_bc=d_bc, occupied_parity=d_occ,
                                 dropped_wraparound=d_path, tol=tol(n),
                                 caught_wrong_bc=bool(d_bc > tol(n)),
                                 caught_occupied=bool(d_occ > tol(n)),
                                 caught_path=bool(d_path > tol(n))))
                if verbose:
                    r = rows[-1]
                    def tag(v, c):
                        return f'{v:.2e} {"CAUGHT" if c else "MISSED"}'
                    print(f'  q={q} n={n} parity={parity}  baseline '
                          f'{base:.1e} | wrong_bc '
                          f'{tag(d_bc, r["caught_wrong_bc"])} | '
                          f'occupied_parity '
                          f'{tag(d_occ, r["caught_occupied"])} | '
                          f'dropped_wraparound '
                          f'{tag(d_path, r["caught_path"])}')
    return rows


def stage_gout(ns=tuple(range(4, 25)), q=2, verbose=True):
    """ `PATTERN.md` section A G3 and section 2.4: report `lambda_2/lambda_1`,
    not only the gap, and check its `n`-dependence.

    Past `n = 12` these are closed-form values, gated below 12 by
    `stage_spectrum`.  The provenance is carried in the row
    (`PATTERN.md` section 0.8 rule 2): `[V]` where the dense route checked it,
    `[D]` where only the closed form did.
    """
    c = q/(q*q + 1.0)
    rows = []
    for n in ns:
        g = g_out_1(n, q)
        rows.append(dict(n=n, q=q, lambda_1=lambda_1(n, q),
                         lambda_2=lambda_2(n, q), g_out_1=g,
                         g_out_1_leading=8*np.pi**2*c/n**3,
                         one_minus_lambda_1=1.0 - lambda_1(n, q),
                         status='[V]' if n <= max(NS) else '[D]'))
        if verbose:
            r = rows[-1]
            print(f'  n={n:>2}  lambda_1 {r["lambda_1"]:.9f}  '
                  f'lambda_2 {r["lambda_2"]:.9f}  '
                  f'g_out(1) {g:.4e}  leading {r["g_out_1_leading"]:.4e}  '
                  f'ratio {g/r["g_out_1_leading"]:.4f}  {r["status"]}')
    return rows


def run(verbose=True):
    cap.hard_cap()
    #: MEASURED, 7.7 s on this interpreter, and the first estimate here was
    #: 200 s -- `cap.check` reported the miss, which is what it is for.  The
    #: dense build dominates and is ~4.0 s at n=12 against ~0.2 s at n=10, so
    #: the model is "the largest n, times the two q, times the two blocks,
    #: plus the teeth's second dense build".
    token = cap.predict('graphs/cycle spectrum closed form', 25.0,
                        ns=list(NS))
    t0 = time.time()
    if verbose:
        print('== the closed form against the dense 2^n route ==')
    spectrum = stage_spectrum(verbose=verbose)
    if verbose:
        print('== teeth: break the closed form on purpose ==')
    teeth = stage_teeth(verbose=verbose)
    if verbose:
        print('== g_out(1) and its n-dependence ==')
    gout = stage_gout(verbose=verbose)
    budget = cap.check(token)
    cap.clear_cap()

    ok = (all(r['passed'] for r in spectrum)
          and all(r['caught_wrong_bc'] and r['caught_path'] for r in teeth)
          and any(r['caught_occupied'] for r in teeth))
    return dict(family='graphs/cycle',
                generated_by='families/graphs/cycle/spectrum.py',
                code_version=1, status='[V]', interpreter=sys.executable,
                cost_seconds=round(time.time() - t0, 3), budget=budget,
                spectrum=spectrum, teeth=teeth, g_out=gout, passed=bool(ok))


if __name__ == '__main__':
    res = run()
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference')
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, 'spectrum.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\nspectrum {"PASSED" if res["passed"] else "FAILED"} in '
          f'{res["cost_seconds"]:.1f}s -> {p}')
    sys.exit(0 if res['passed'] else 1)
