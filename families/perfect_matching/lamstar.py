#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`lambda_*`'s finite-`n` residual coefficient, MEASURED HERE rather than imported.

WHY THIS FILE EXISTS.  `theory.tex` section "which `1/N` to use" once cited an
upstream residual pair (`1.57` at `n=64`, `1.37` at `n=256`) as the evidence for
`lambda_* = 2/(q^2+1) + 1/(N-1)`.  The Archivist found that pair is `~3x` the
two other upstream statements of the same quantity and *decreasing* in `n`,
which no genuine `c/N^2` residual does; it was discarded (theory.tex, Correction
2026-08-29).  What replaced it were the OTHER TWO UPSTREAM NUMBERS -- `+0.53`
from `pcg_notes.tex` and `a_2 - 1 = 0.524` from the eigenstructure note.  Better
evidence, still imported.  `PATTERN.md` section 0.8 item 2 is explicit that a
correct number under a stale provenance label is the failure that survives
longest, so the repair is not finished while the supporting figure is somebody
else's.  This file measures it on our own shell chain.

WHAT IS MEASURED, and it is two coefficients not one:

    lambda_1(n, q=2) = 2/5 + a_1/n + a_2/n^2 + a_3/n^3 + ...

`a_2` is the coefficient of the `1/n` expansion; the residual left after
subtracting the `1/(N-1)` form is `a_2 - 1`, because
`1/(N-1) = 1/N + 1/N^2 + O(N^-3)` absorbs exactly one of it.  Both are reported,
because the two upstream sources quote different ones and conflating them is how
the 3x error entered.

INDEXING.  `lambda_1` here is `PATTERN.md` section 0.6 item 7's -- the
SUBDOMINANT eigenvalue, with `lambda_0 = 1` the Haar mode.  The same number is
called `lambda_2` in this family's older working notes and in `anticon.py`,
which predate the convention sweep.  The VALUES are unchanged.

THE GAUGE, AND WHY THE PRODUCTION ROUTE IS THE STOCHASTIC ONE.  `PATTERN.md`
section 0.6 item 4: the symmetrised gauge `D^{1/2} L D^{-1/2}` has condition
number `sqrt(pi_max/pi_min)`, which for this chain is `1e153` at `n = 512`, and
past the crossover a dense solve returns plausible noise in the tails rather
than erroring.  The measured crossover for this chain is `N ~ 200`.  The
EIGENVALUE, though, is not a tail quantity: `lambda_1` is isolated (`0.40`
against a next level at `0.17`) and well conditioned, so `stage_gate` measures
the disagreement between three routes instead of assuming the ceiling applies.
It comes out at `3e-15` up to `n = 1024`.  Do not read this as licence for the
symmetrised gauge generally -- it is licence for ONE isolated eigenvalue.
"""

import json
import sys
import time
from math import comb
from pathlib import Path

import numpy as np

from . import cap
from . import lumped as LU

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'lamstar.json'
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/lamstar.py'


def record(rows, **kw):
    row = dict(family='perfect_matching', notion='spectral_gap_weak',
               sector='same', q=2, n=None, value=None, route=None,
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


def even_block(n, q=2):
    """ `(L, Pi)`: the shell chain restricted to the even-parity weights.

    `A7`: `b = 0` has `|b| = 0`, so its Haar reference is the EVEN block's
    stationary measure and the odd block is a different chain with a different
    one.  Restricting is not an optimisation.
    """
    W = LU.shell_layer_matrix(n, q)
    Pi = LU.shell_reference(n, q)
    keep = Pi > 0
    return W[np.ix_(keep, keep)], Pi[keep]


def subdominant(n, q=2, route='stochastic'):
    """ `lambda_1` of the shell chain, in the requested gauge.

    `'stochastic'`   `L` itself, non-symmetric `dgeev`.  The production route.
    `'symmetrised'`  `D^{1/2} L D^{-1/2}`, `eigh`.  Faster and, past this
                     chain's measured `N ~ 200` gauge ceiling, not to be
                     trusted for anything read off an eigenVECTOR.
    `'power'`        deflated power iteration on the deviation in the ratio
                     gauge, `numpy.longdouble`, reprojected every step.  Shares
                     no LAPACK path with either of the above.
    """
    L, Pi = even_block(n, q)
    if route == 'stochastic':
        w = np.sort(np.abs(np.linalg.eigvals(L)))[::-1]
    elif route == 'symmetrised':
        s = np.sqrt(Pi)
        S = s[:, None]*L/s[None, :]
        w = np.sort(np.abs(np.linalg.eigvalsh(0.5*(S + S.T))))[::-1]
    elif route == 'power':
        Ld = np.asarray(L, dtype=np.longdouble)
        P = np.asarray(Pi/Pi.sum(), dtype=np.longdouble)
        u = np.zeros(Ld.shape[0], dtype=np.longdouble)
        u[0] = 1.0
        u -= P.dot(u)
        rate = 0.0
        for _ in range(400):
            v = Ld @ u
            v -= P.dot(v)                     # PATTERN.md 0.6 item 6
            nv = float(np.sqrt((v*v).sum()))
            if nv == 0.0:
                break
            rate = nv/float(np.sqrt((u*u).sum()))
            u = v/nv
        return rate
    else:
        raise ValueError(route)
    if abs(w[0] - 1.0) > 1e-10:
        raise AssertionError(
            f'the shell chain\'s top eigenvalue is {w[0]!r}, not 1 at n={n}: '
            f'the restriction to the even block is not stochastic, so nothing '
            f'below is a Markov spectrum.')
    return float(w[1])


# --------------------------------------------------------------- the stages
def stage_gate(sizes=(64, 200, 512, 1024), q=2):
    """ Three routes to one eigenvalue, and the disagreement is the error bar.

    `PATTERN.md` section 0.1: a bug in the object is a bug in every readout at
    once, so the gate has to be against something that shares as little as
    possible.  These three share `shell_layer_matrix` -- which is itself a
    second derivation, cross-checked against the pair chain in
    `phase13.py::shell` -- and nothing else: two different LAPACK drivers in
    two different gauges, and one iteration in extended precision that calls
    neither.
    """
    tok = cap.predict('lamstar.gate: 3 routes x 4 sizes to n=1024', 45.0,
                      ns=max(sizes))
    out = []
    for n in sizes:
        t0 = time.time()
        vals = {r: subdominant(n, q, r)
                for r in ('stochastic', 'symmetrised', 'power')}
        ref = vals['stochastic']
        worst = max(abs(v/ref - 1.0) for v in vals.values())
        for r, v in vals.items():
            record(out, n=n, q=q, value=v, route=f'shell_chain/{r}',
                   tolerance=worst, cost_seconds=round(time.time() - t0, 3))
        print(f'n={n:5d}  ' + '  '.join(f'{r}={v:.13f}' for r, v in vals.items())
              + f'   worst relative spread {worst:.1e}')
        if worst > 1e-12:
            raise AssertionError(
                f'the three routes to lambda_1 disagree by {worst:.3e} at '
                f'n={n}. An isolated eigenvalue is not a tail quantity and '
                f'should not care about the gauge; if it does, the ceiling of '
                f'PATTERN.md 0.6 item 4 has reached the eigenvalue and no '
                f'residual coefficient below is meaningful.')
    cap.check(tok)
    write(out, 'gate')


def stage_residual(sizes=(64, 128, 200, 256, 400, 512, 800, 1024), q=2):
    """ The residual coefficient, both conventions, ours.

    Reports, at each `n`:
      `a2_eff(1/N)`     `(lambda_1 - 2/(q^2+1) - 1/n) * n^2`      -> `a_2`
      `a2_eff(1/(N-1))` `(lambda_1 - 2/(q^2+1) - 1/(n-1)) * n^2`  -> `a_2 - 1`
    and a two-point Richardson `a_2 + a_3/n` fit on consecutive sizes.

    The two columns differ by exactly `1 + O(1/n)` at every `n` BY
    CONSTRUCTION, which is the point: the 3x-off figure that used to be cited
    here is consistent with the `1/N` column having been labelled `1/(N-1)`,
    and the two columns printed side by side is what makes that visible.
    """
    tok = cap.predict('lamstar.residual: 8 sizes to n=1024', 35.0,
                      ns=max(sizes))
    mu2 = 2.0/(q*q + 1.0)
    out, seen = [], []
    print(f'{"n":>5} {"lambda_1":>16} {"a2_eff(1/N)":>13} '
          f'{"a2_eff(1/(N-1))":>16}')
    for n in sizes:
        t0 = time.time()
        lam = subdominant(n, q)
        e_n = (lam - mu2 - 1.0/n)*n*n
        e_n1 = (lam - mu2 - 1.0/(n - 1))*n*n
        seen.append((n, e_n))
        record(out, n=n, q=q, value=lam, route='shell_chain/stochastic',
               cost_seconds=round(time.time() - t0, 3))
        record(out, n=n, q=q, value=e_n, route='residual_x_n2 vs 1/N')
        record(out, n=n, q=q, value=e_n1, route='residual_x_n2 vs 1/(N-1)')
        print(f'{n:5d} {lam:16.13f} {e_n:13.6f} {e_n1:16.6f}')
    cap.check(tok)
    print(f'\n{"pair":>13} {"a_2":>10} {"a_3":>9}')
    for (n1, x1), (n2, x2) in zip(seen[:-1], seen[1:]):
        a2 = (x2*n2 - x1*n1)/(n2 - n1)
        a3 = (x1 - x2)*n1*n2/(n2 - n1)
        record(out, n=n2, q=q, value=a2, route=f'richardson a_2 on {n1},{n2}')
        record(out, n=n2, q=q, value=a3, route=f'richardson a_3 on {n1},{n2}')
        print(f'{n1:5d},{n2:5d} {a2:10.6f} {a3:9.4f}')
    write(out, 'residual')


STAGES = {'gate': stage_gate, 'residual': stage_residual}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: lamstar.py <{"|".join(STAGES)}>')
    cap.hard_cap()
    STAGES[sys.argv[1]]()
