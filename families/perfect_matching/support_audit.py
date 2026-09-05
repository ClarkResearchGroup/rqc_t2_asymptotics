#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
F30's blast radius, measured on this family: does any PM number move?

THE FINDING BEING CHECKED (audit F30, `docs/auditor_suggestions.md`).  The support
mask in `shared.notions.row_functionals` was `H > SUPPORT_TOL * rowmax` with
`SUPPORT_TOL = 1e-12`.  The tolerance is relative -- which is what `PATTERN.md`
section 0.6 item 2 asks for -- but relative to the ROW MAXIMUM, while the thing
it has to clear is the reference's own DYNAMIC RANGE, which is exponential in
`n`: `pi_min/pi_max = (q^2-1)^-(n-1)` in the mixed sector, `8^-(n-1)` at
`q = 3`.  Past the size where those cross, the mask deletes the smallest-`pi`
labels -- and those are exactly the labels where `K/H` is largest, so the max
is taken over a set that excludes its own argmax.  It under-reports, which is
the direction that certifies a design that has not been certified.

**THIS FILE DOES NOT PATCH `shared/`.**  The repair there is the shared owner's
and has landed: `_support_mask` now takes a `reference` declaration and, when
undeclared, computes BOTH masks and refuses if they differ.  What this file
does is measure what that repair is worth to this family -- which published
numbers were exposed, over what range, and by how much they would have moved.
Where a corrected mask is needed to measure with, it is built here, in the
family, from `reference='closed_form'`: every Haar reference this family hands
to a row functional comes from `shared.kernels.haar_row` / `haar_kernel`, which
are closed forms with exact zeros, so `H > 0` is both correct and safe for
them.  `rows.py` now says so at its call sites rather than relying on the two
masks happening to agree.

THREE THINGS ARE MEASURED, and the third was not in the finding.

`stage_range`  the dynamic-range table, re-derived here and checked entrywise
               against `shared.kernels.stationary`, plus the first `n` at which
               the old mask bites.  **PM only runs EVEN `n`** -- a perfect
               matching of `K_n` needs one -- so F30's `n = 15` (`q=3` mixed)
               and `n = 27` (`q=2` mixed) are not sizes this family can be at.
               The first PM-legal sizes are `16` and `28`.
`stage_argmax` where the relative-error max is actually attained, in the
               reference measure.  Measured: at EXACTLY `pi_min`, at every `n`
               and both `q`.  So the first label the old mask deleted was the
               argmax itself, not a bystander -- the mechanism F30 describes,
               with a number on it -- and the under-report is quantified by
               deleting the same shells at sizes we can reach.
`stage_shell`  the same defect shape in THIS FAMILY'S OWN code, found while
               checking the above, and now repaired.  `lumped.shell_reference`
               used to form `Pi[C] = m(C) pi(w)` as a product of two floats, and
               `pi(w)` UNDERFLOWS float64 hundreds of sizes before `Pi` does;
               `shell_curve`'s `keep = Pi > 0` then silently dropped the classes
               that underflowed.  At `n = 1024` -- a size `docs/theory/theory.tex` quotes as
               `[V] here` -- that was 307 of 513 even classes gone and 11%
               relative error in the survivors.  `shell_reference` now forms the
               same expression as one big-integer division (422 of 513 at
               `n = 1024`; the rest are genuinely below the double range, which
               is `SHELL_REFERENCE_COMPLETE_TO`'s business).  This stage keeps
               the superseded formation alive locally and compares, so the
               regression stays visible: **the published curve does not move**,
               `2.2e-16` over `T <= 40` at `n = 200, 512, 1024`.
"""

import json
import sys
import time
from math import comb
from pathlib import Path

import numpy as np

from shared import kernels as K_
from shared import notions as NO

from . import cap
from . import lumped as LU
from . import recursion as RC, rows as RW

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'support_audit.json'
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/support_audit.py'


def record(rows, **kw):
    row = dict(family='perfect_matching', notion=None, sector=None, q=None,
               n=None, T=None, value=None, route=None, status='[V]',
               tolerance=None, cost_seconds=None, generated_by=GENERATED_BY,
               code_version=CODE_VERSION)
    row.update(kw)
    rows.append(row)


def write(rows, stage):
    OUT.parent.mkdir(parents=True, exist_ok=True)
    blob = json.loads(OUT.read_text()) if OUT.exists() else {}
    blob[stage] = rows
    OUT.write_text(json.dumps(blob, indent=1, sort_keys=True,
                              default=float) + '\n')
    print(f'wrote {len(rows)} rows to {OUT} under stage {stage!r}')


def dynamic_range_closed_form(n, q, sector):
    """ `pi_min/pi_max` over the reference's support, in closed form.

    same-sign  `pi(a) ~ (q+1)^(n-w) (q-1)^w` on one parity block, so the ratio
               between the extreme weights of that block is `((q-1)/(q+1))^n`.
    mixed      `pi(a) ~ (q^2-1)^(n-w)` with the all-ones label EXCLUDED (it is
               the absorbing identity Pauli and carries `delta_b`, not this
               measure -- `PATTERN.md` 0.6 item 5), so the smallest supported
               weight is `w = n-1` and the ratio is `(q^2-1)^-(n-1)`.
    """
    if sector == 'same':
        return ((q - 1.0)/(q + 1.0))**n
    if sector == 'mixed':
        return (q*q - 1.0)**(-(n - 1))
    raise ValueError(sector)


def first_masked_n(q, sector, tol=NO.SUPPORT_TOL, even_only=True):
    """ The smallest `n` at which `H > tol*rowmax` deletes genuine support.

    `even_only` is the PM correction to F30's table: this family has no odd
    `n`, so an odd crossing size is not a size it can be at.
    """
    n = 4
    while dynamic_range_closed_form(n, q, sector) >= tol:
        n += 1
    if even_only and n % 2:
        n += 1
    return n


def masks_agree(H, tol=NO.SUPPORT_TOL):
    """ `(agree, n_differing)` for the two masks on this reference. """
    H = np.asarray(H, float)
    exact = H > 0.0
    rel = H > tol*np.max(H, axis=1, keepdims=True)
    return bool(np.array_equal(exact, rel)), int(np.count_nonzero(exact != rel))


# --------------------------------------------------------------- the stages
def stage_range(sizes=(4, 6, 8, 10, 12, 14, 16), qs=(2, 3)):
    """ The dynamic range, ours, gated entrywise against `stationary`. """
    tok = cap.predict('support_audit.range: stationary() to n=16', 1.0,
                      ns=max(sizes))
    out = []
    print(f'SUPPORT_TOL = {NO.SUPPORT_TOL:.0e}')
    for q in qs:
        for sector in ('same', 'mixed'):
            worst = 0.0
            for n in sizes:
                pi = K_.stationary(n, q, sector, 0)
                pos = pi[pi > 0]
                meas = float(pos.min()/pos.max())
                closed = dynamic_range_closed_form(n, q, sector)
                worst = max(worst, abs(meas/closed - 1.0))
                record(out, n=n, q=q, sector=sector, value=meas,
                       route='pi_min/pi_max, measured from stationary()',
                       tolerance=abs(meas/closed - 1.0))
            fm_any = first_masked_n(q, sector, even_only=False)
            fm_pm = first_masked_n(q, sector, even_only=True)
            record(out, q=q, sector=sector, value=fm_any,
                   route='first n where the row-max mask deletes support')
            record(out, q=q, sector=sector, value=fm_pm,
                   route='first EVEN n (PM-legal) where it deletes support')
            print(f'q={q} {sector:5s}: closed form matches stationary() to '
                  f'{worst:.1e} over n={min(sizes)}..{max(sizes)}; '
                  f'first masked n = {fm_any} (any), {fm_pm} (PM, even only)')
            if worst > 1e-14:
                raise AssertionError(
                    f'the closed form for pi_min/pi_max disagrees with '
                    f'stationary() by {worst:.3e} at q={q}, {sector}. Every '
                    f'crossing size below is computed from that form, so it '
                    f'has to be the same object.')
    # PM's own reach, so the crossing sizes can be read against something.
    for what, n in (('dense_2n_recursive / sn_rows (label space)', 14),
                    ('pair chain (lumped, same-sign only)', 80),
                    ('shell chain (lumped, same-sign only)', 1024)):
        record(out, value=n, route=f'PM reach: {what}')
    print('PM reach: n=14 in label space (both sectors), n=80/1024 lumped '
          '(same-sign only). The mixed sector has NO lumped route here.')
    cap.check(tok)
    write(out, 'range')


def stage_argmax(sizes=(8, 10, 12), qs=(2, 3), depths=(4, 6, 10)):
    """ Where the max is attained, and what deleting the tail shells costs.

    `drop = m` removes the `m` supported weight shells of smallest `pi`, i.e.
    `w = n-1, n-2, ...` (the all-ones label at `w = n` is not in the mixed
    support at all and is never one of them).  At `q=3, n=16` the old mask
    deletes `w = 14` and `w = 15`, i.e. `m = 2`; the column below is what that
    costs at the sizes we can reach.
    """
    tok = cap.predict('support_audit.argmax: mixed layers to n=12, 2 q, 3 T',
                      3.0, ns=max(sizes))
    out = []
    print(f'{"n":>4} {"q":>2} {"T":>3} {"eps_r(mixed)":>13} '
          f'{"pi(argmax)/pi_max":>18} {"= pi_min?":>10} '
          f'{"drop 1":>8} {"drop 2":>8}')
    for n in sizes:
        w = np.bitwise_count(np.arange(1 << n, dtype=np.int64))
        rowsel = [(1 << k) - 1 for k in range(n + 1)]
        for q in qs:
            t0 = time.time()
            L = RC.layer_matrix_recursive(n, q, 'mixed')
            H = RW.haar_block(n, q, 'mixed', rowsel)
            blocks = RW.propagate(L, rowsel, list(depths))
            pi_ratio = dynamic_range_closed_form(n, q, 'mixed')
            for T in depths:
                B = blocks[T]
                val, col, at, _ = NO.pair_functional(B, H, 'closed_form')
                i = int(np.argmax(val))
                sup = H > 0.0
                dev = np.abs(np.where(sup, B/np.where(sup, H, 1.0), 1.0) - 1.0)
                full = float(dev.max())
                costs = []
                for m in (1, 2):
                    keep = sup & (w[None, :] <= n - 1 - m)
                    costs.append(full/float(np.where(keep, dev, 0.0).max()))
                pinned = abs(at[i]/pi_ratio - 1.0) < 1e-9
                record(out, n=n, q=q, T=T, sector='mixed', value=full,
                       notion='relative_strong',
                       route='eps_r over the full closed-form support',
                       cost_seconds=round(time.time() - t0, 3))
                record(out, n=n, q=q, T=T, sector='mixed', value=float(at[i]),
                       route='pi(argmax)/pi_max at the reported max',
                       tolerance='equals pi_min/pi_max' if pinned else 'no')
                for m, c in zip((1, 2), costs):
                    record(out, n=n, q=q, T=T, sector='mixed', value=c,
                           route=f'under-report factor, {m} smallest-pi '
                                 f'shell(s) deleted')
                print(f'{n:4d} {q:2d} {T:3d} {full:13.4e} {at[i]:18.3e} '
                      f'{str(pinned):>10} {costs[0]:8.3f} {costs[1]:8.3f}')
            del L, blocks
    cap.check(tok)
    write(out, 'argmax')


def stage_shell(sizes=(200, 512, 1024), q=2, Tmax=40):
    """ The family's own instance: `shell_reference` underflows, and what of.

    `Pi[w] = C(n,w) (q+1)^(n-w) (q-1)^w / Z` is representable in float64 far
    past the size at which its factor `pi(w) = (q+1)^(n-w)(q-1)^w / Z` is, so
    forming the product in that order loses classes that the same expression
    formed as ONE big-integer division keeps.  This stage compares the two and
    then asks the only question that matters: does the published curve move.
    """
    tok = cap.predict('support_audit.shell: shell chain to n=1024', 20.0,
                      ns=max(sizes))
    out = []
    print(f'{"n":>5} {"even classes":>13} {"kept, superseded":>17} '
          f'{"kept, now":>10} {"worst rel err":>14} {"curve moves by":>15}')
    for n in sizes:
        t0 = time.time()
        # the SUPERSEDED formation, reconstructed here so the regression stays
        # visible after `lumped.shell_reference` was repaired: `pi` first as a
        # float, then multiplied by the class multiplicity.
        pi = LU.pi_label(n, q, 0)
        mult = np.array([comb(n, k) if k % 2 == 0 else 0.0
                         for k in range(n + 1)], dtype=float)
        Pi_code = pi*mult
        Pi_exact = LU.shell_reference(n, q)
        n_even = (n//2) + 1
        both = (Pi_code > 0) & (Pi_exact > 0)
        err = float(np.abs(Pi_code[both]/Pi_exact[both] - 1.0).max())

        W = LU.shell_layer_matrix(n, q)
        curves = {}
        for name, Pi in (('code', Pi_code), ('exact', Pi_exact)):
            keep = Pi > 0
            u, _ = LU.run(W[np.ix_(keep, keep)], Pi[keep], 0,
                          list(range(1, Tmax + 1)))
            curves[name] = np.array([float(u[T][0])
                                     for T in range(1, Tmax + 1)])
        moved = float(np.abs(curves['code']/curves['exact'] - 1.0).max())
        record(out, n=n, q=q, sector='same', value=int((Pi_code > 0).sum()),
               route='shell classes kept, superseded float product',
               tolerance=n_even, cost_seconds=round(time.time() - t0, 3))
        record(out, n=n, q=q, sector='same', value=int((Pi_exact > 0).sum()),
               route='shell classes kept, shell_reference as repaired')
        record(out, n=n, q=q, sector='same', value=err,
               route='worst relative error in the surviving Pi entries')
        record(out, n=n, q=q, sector='same', value=moved,
               notion='anticoncentration', tolerance=Tmax,
               route='worst relative change in the published curve, T<=Tmax')
        print(f'{n:5d} {n_even:13d} {int((Pi_code > 0).sum()):17d} '
              f'{int((Pi_exact > 0).sum()):10d} {err:14.2e} {moved:15.2e}')
        if moved > 1e-13:
            raise AssertionError(
                f'the anticoncentration curve at n={n} moves by {moved:.3e} '
                f'when the reference is formed without the underflowing '
                f'intermediate. That is a published [V]-here number changing, '
                f'not a latent hazard: docs/theory/theory.tex section 2 has to move with '
                f'it.')
    cap.check(tok)
    write(out, 'shell')


STAGES = {'range': stage_range, 'argmax': stage_argmax, 'shell': stage_shell}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: support_audit.py <{"|".join(STAGES)}>')
    cap.hard_cap()
    STAGES[sys.argv[1]]()
