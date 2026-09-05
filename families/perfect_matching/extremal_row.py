#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The mixed sector's extremal row is the weight-one Pauli -- measured here.

WHY IT NEEDED ITS OWN FILE.  `docs/theory/theory.tex` section 4 reads the Koenigs linearizer
a distance `delta = q^2/N` from the repelling fixed point, and the whole `n^p`
of the strong measurable/additive row comes from that `delta`.  `delta = q^2/N`
is `v = q^2(1 - h/N)` evaluated at `h = 1`, so **the exponent rests on a
dominant-LABEL claim, not on a spectral one**: that the row attaining the mixed
max is the Pauli of support size 1.  `PATTERN.md` section 0.5 is explicit that
the label claim is the half no shared method can supply and that a verified
range established for one claim does not transfer to another.  The claim was on
record with an upstream range; this file puts our own range beside it.

WHAT `h` IS, because the label convention inverts it and that is a live trap.
In the mixed sector `a_i = 1` is the identity Pauli on site `i` (the rank-one
projector the global twirl fixes) and `a_i = 0` is a non-identity one.  So

    Pauli support size  h = #{i : a_i = 0} = n - |a| ,

and the weight-one Pauli is the label of Hamming weight `n - 1`, NOT of weight
1.  The all-ones label is `h = 0`, the identity Pauli, whose Haar reference is
`delta_b` rather than the support measure (`PATTERN.md` 0.6 item 5).  A reader
who takes "weight-one" as a Hamming weight lands on `h = n - 1` and gets a row
that is nowhere near extremal.

WHAT IS REPORTED, and the tie count is not decoration.  `PATTERN.md` 0.6 item 6
and audit F20: an argmax without a tie count beside it is not a finding.  Here
the `S_n` reduction makes it load-bearing twice over -- the route carries `n+1`
weight representatives, so a tie among representatives is a tie among
`sum_w C(n,w)` labels, and reporting the representative count would say "1 label
is optimal" where `n` are.  The measured count is exactly `n`, which is
`C(n, n-1)`: the whole weight-`(n-1)` class ties and nothing else does.  That is
the shape the claim should have -- the extremal object is a CLASS, and the
`S_n`-invariance of the uniform matching mixture is why.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np

from shared import notions as NO

from . import cap
from . import recursion as RC, rows as RW

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'extremal_row.json'
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/extremal_row.py'


def record(rows, **kw):
    row = dict(family='perfect_matching', notion='relative_strong',
               sector='mixed', q=None, n=None, T=None, value=None, route=None,
               status='[V]', tolerance=None, cost_seconds=None,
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


def stage_argmax_row(sizes=(8, 10, 12), qs=(2, 3), depths=(4, 8, 12)):
    """ Which query row attains the mixed max, exhaustively over all `n+1`
    weight classes, with the tie count put back over all `2^n` labels. """
    tok = cap.predict('extremal_row: mixed layers to n=12, 2 q, 3 T', 1.5,
                      ns=max(sizes))
    out = []
    print(f'{"n":>4} {"q":>2} {"T":>3} {"argmax |a|":>11} {"h":>3} '
          f'{"ties/2^n":>9} {"= n?":>6} {"value":>12}')
    for n in sizes:
        rowsel = [(1 << k) - 1 for k in range(n + 1)]
        for q in qs:
            t0 = time.time()
            L = RC.layer_matrix_recursive(n, q, 'mixed')
            H = RW.haar_block(n, q, 'mixed', rowsel)
            RW.assert_reference_is_the_layers_fixed_point(H, L)
            blocks = RW.propagate(L, rowsel, list(depths))
            for T in depths:
                val, _, _, _ = NO.pair_functional(blocks[T], H, 'closed_form')
                v, lab, ties = RW.best_row_with_multiplicity(
                    val, list(range(n + 1)), rowsel, n)
                w = int(bin(int(lab)).count('1'))
                h = n - w
                record(out, n=n, q=q, T=T, value=h,
                       route='Pauli support size of the extremal query row',
                       tolerance=ties, cost_seconds=round(time.time() - t0, 3))
                record(out, n=n, q=q, T=T, value=v,
                       route='eps_r at the extremal row')
                print(f'{n:4d} {q:2d} {T:3d} {w:11d} {h:3d} {ties:9d} '
                      f'{str(ties == n):>6} {v:12.4e}')
                if h != 1:
                    raise AssertionError(
                        f'the mixed extremal row at n={n}, q={q}, T={T} has '
                        f'Pauli support h={h}, not 1. docs/theory/theory.tex section 4 '
                        f'reads the Koenigs linearizer at delta = q^2/N '
                        f'BECAUSE h=1; a different h is a different delta and '
                        f'a different exponent p, not a worse constant.')
                if ties != n:
                    raise AssertionError(
                        f'the extremal row ties {ties} ways at n={n}, not {n}. '
                        f'The claim is that the whole weight-(n-1) class is '
                        f'extremal and nothing else is; a count that is not '
                        f'C(n, n-1) means the tie is not the S_n orbit.')
            del L, blocks
    cap.check(tok)
    write(out, 'argmax_row')


STAGES = {'argmax_row': stage_argmax_row}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: extremal_row.py <{"|".join(STAGES)}>')
    cap.hard_cap()
    STAGES[sys.argv[1]]()
