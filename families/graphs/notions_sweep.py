#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ADDITIVE AND MEASURABLE, WEAK AND STRONG, for the `edge_averaged` graph cells.

Fills four of the columns left `--` in `theory/all_families.tex` for
`graphs/complete`, `graphs/cycle` and `graphs/path`.  `relative_strong` is
DELIBERATELY NOT COMPUTED HERE -- it is assigned to a dedicated agent, it is in
a different complexity class (`T = Theta(n)` against `Theta(ln n)`), and it is
the one notion with no dominant-pair theorem for any family.  Asking for it
raises rather than returning a number.

WHY ONE FILE AND NOT THREE.  The only family-specific input below is
`ensemble.layers(n)`.  Everything else -- the sector loop, the row convention,
the readouts -- is identical across the four `edge_averaged` graph cells, and
`CONVENTIONS.md` Section 1 forbids duplicating family-independent code into
`families/`.  It sits at `families/graphs/` because that is the scope it
actually covers.  `graphs/star` is INCLUDED in the family table below but is
NOT run by default: its own `notions_all.py` already computes these notions by
an orbit reduction that reaches `n = 28`, and re-deriving them densely to
`n = 10` would be a worse number wearing the same name.

OWNERSHIP.  Manager-written, cross-family.  It is not any implementer's file.
If a family's own implementer produces a better route for its cell -- as star
did -- that route wins and this one becomes the gate it is checked against.

THE THREE THINGS THAT ARE NOT BOOKKEEPING:

1. **`A1` is DECLARED `True`, status `[D]`, per cell.**  `shared/notions.py`
   refuses a default, correctly.  Every layer of an `edge_averaged` family is
   ONE Haar gate on one uniformly drawn edge, drawn i.i.d. across depth, so the
   depth-`T` layer word is a single repeated letter and is trivially a
   palindrome at every depth.  The mechanism that makes `A1` fail for brickwork
   at even depth -- a non-palindromic word -- cannot arise under this layer
   rule.  This is the argument `graphs/star` and `graphs/path` already record;
   it is `[D]` and not `[V]` because no orientation-word sweep exists in this
   repo to measure it against.  `stage_gate` runs both settings and asserts the
   weak notions are untouched, which is the one thing the declaration must not
   do.

2. **The spectral gap is not recomputed.**  `period_kernels` is omitted, so
   `notions_at_depth` returns seven notions rather than nine.  The gap is a
   property of one period, it is already in the table in closed form for all
   seven ensembles, and it is 92% of the cost of the call (2.31 s against
   0.185 s at `n = 10`).  Recomputing a column we already have in closed form,
   at five times the price, to less precision, is not a check.

3. **Depth-to-reach is read off the local rate, never off a fit.**  Per the
   user's standing decision (no curve fitting) and `STATUS.md`: the adjacent-
   pair local rate `lam(T) = eps(T+1)/eps(T)` is watched until it plateaus, the
   amplitude is `A = eps(T)/lam^T` read in the plateau, and depth-to-reach
   follows in closed form.  The plateau has an UPPER end as well as a lower one
   -- the local rate turns back up at the float64 floor -- so the plateau
   window is chosen inside both, and the window actually used is recorded per
   row rather than assumed.

Run:  python families/graphs/notions_sweep.py [--nmax N] [--families a,b,c]
"""

import argparse
import json
import os
import platform
import sys
import time
from importlib import import_module

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import shared.kernels as K            # noqa: E402
import shared.notions as N            # noqa: E402

#: The `edge_averaged` graph cells this file covers. `star` is listed so the
#: coverage is legible, and excluded from the default run for the reason in
#: the module docstring.
FAMILIES = ('complete', 'cycle', 'path')
ALL_FAMILIES = ('complete', 'cycle', 'path', 'star')

#: The four notions this file exists to produce. `relative_strong` is absent
#: by decision, not by oversight -- see the module docstring.
TARGET = ('additive_weak', 'additive_strong',
          'measurable_weak', 'measurable_strong')

#: Also carried, because they cost nothing once the kernels exist and they are
#: the two entries already in the table -- so every run re-derives a published
#: number and would show a disagreement rather than hide one.
GATE = ('anticoncentration', 'relative_weak')

#: `A1` (transposition invariance). Derived, not measured -- see docstring (1).
A1_LICENSED = True
A1_STATUS = ('[D] derived: the edge_averaged layer word is a single repeated '
             'letter, hence a palindrome at every depth; no orientation-word '
             'sweep exists in this repo to make it [V]')

#: Below this the curve is at the float64 floor and the local rate turns back
#: up. `row_functional_floor(n)` is the shared estimate; the factor is the same
#: 64x headroom `graphs/star` uses.
FLOOR_FACTOR = 64.0

#: HEADROOM above the floor that a fit window must keep. Clearing the floor is
#: not enough -- this project's own recorded lesson, and `complete` n=4 walked
#: straight into it: with "prefer the latest window" and a bare `> floor` test,
#: the window landed at [97, 104] hard against the floor and the eigenvalue
#: gate loosened by 25x (2.5e-3 against 9e-5 at every other n). The amplitude
#: moved 0.68 -> 0.86 on the same curve. Headroom, not clearance.
HEADROOM = 1e3


#: ONE `apply_layer` call is ONE GATE under `edge_averaged`. `layers(n)` returns
#: `[[e] for e in edges(n)]` -- a MIXTURE of `C(n,2)` single-edge gate sets,
#: averaged, not a sweep over them. `len(layers(n))` is the number of gate sets
#: in the mixture and is NOT a gate count; using it divides every rate by
#: `C(n,2)`. This is the `n`-factor the table's own header warns enters a
#: cross-family claim through a silent depth unit, met here on the first run.
GATES_PER_LAYER = 1


def ensemble_for(fam):
    """ The one family-specific input. """
    return import_module(f'families.graphs.{fam}.ensemble')


def one_layer_kernel(fam, n, q, sector='same'):
    """ The depth-1 kernel, for the eigenvalue gate below. """
    ens = ensemble_for(fam)
    L = 1 << n
    S = np.eye(L).reshape((2,) * n + (L,))
    S = K.apply_layer(S, ens.layers(n), q, sector)
    return S.reshape(L, L).T


def eigenvalue_gate(fam, n, q, measured_lambda, rtol=5e-3):
    """ The extracted decay rate MUST equal the subdominant same-sign
    eigenvalue of one layer.

    This is the check that caught the gate-count bug on the first run, and it
    is the reason the local-rate route can be trusted at all: it ties a
    quantity read off a curve to one read off an eigensolve, by two routes that
    share no code past `apply_layer`.
    """
    lam = float(N.subdominant_modulus(one_layer_kernel(fam, n, q)))
    rel = abs(measured_lambda - lam) / max(lam, 1e-300)
    return {'lambda_eigensolve': lam,
            'lambda_local_rate': float(measured_lambda),
            'relative_disagreement': rel,
            'pass': bool(rel <= rtol)}


def curves(fam, n, q, tmax, every=1):
    """ Every notion in `TARGET + GATE`, at each depth up to `tmax`.

    Dense `2^n x 2^n` route, ROW convention -- `dense[b, a] = K^T(b, a)`, each
    row a probability vector. The transpose carries columns, which are not
    probability vectors; see `shared/notions.py`.
    """
    ens = ensemble_for(fam)
    assert ens.LAYER_RULE == 'edge_averaged', \
        f'{fam}: this file covers edge_averaged only, got {ens.LAYER_RULE}'
    L = 1 << n
    edges = ens.layers(n)
    S = {s: np.eye(L).reshape((2,) * n + (L,)) for s in K.SECTORS}
    out = []
    for t in range(1, tmax + 1):
        for s in K.SECTORS:
            S[s] = K.apply_layer(S[s], edges, q, s)
        if t % every and t != tmax:
            continue
        dense = {s: S[s].reshape(L, L).T for s in K.SECTORS}
        a = N.notions_at_depth(dense, n, q,
                               sector_collapse_licensed=A1_LICENSED)
        rec = {'depth': t}
        rec.update({k: float(a[k]) for k in TARGET + GATE})
        out.append(rec)
    return out


def local_rates(depths, values):
    """ `lam(T) = eps(T+1)/eps(T)` on adjacent pairs. No fit. """
    r = []
    for i in range(len(values) - 1):
        prev, nxt = values[i], values[i + 1]
        if prev <= 0.0 or nxt <= 0.0:
            r.append(None)
            continue
        step = depths[i + 1] - depths[i]
        r.append((nxt / prev) ** (1.0 / step))
    return r


def plateau(depths, values, floor, rtol=2e-3):
    """ The window where the local rate is flat, bounded BELOW the float64
    floor as well as above the elbow.

    Returns `(lam, amplitude, i0, i1)` or `None`. The upper bound matters: the
    local rate turns back up once the curve reaches the floor, so a plateau
    detector that only looks for the elbow will happily sit in the noise.
    """
    ok = [i for i, v in enumerate(values) if v > floor * HEADROOM]
    if len(ok) < 4:
        return None
    rates = local_rates(depths, values)
    best = None
    for i0 in ok:
        if i0 + 2 >= len(rates):
            break
        run = []
        for j in range(i0, min(len(rates), max(ok))):
            if rates[j] is None or values[j] <= floor * HEADROOM:
                break
            run.append(rates[j])
            if len(run) >= 3:
                lo, hi = min(run), max(run)
                if (hi - lo) / max(hi, 1e-300) > rtol:
                    run.pop()
                    break
        if len(run) >= 3:
            lam = float(np.exp(np.mean(np.log(run))))
            i1 = i0 + len(run)
            amps = [values[k] / lam ** depths[k] for k in range(i0, i1 + 1)]
            cand = (lam, float(np.exp(np.mean(np.log(amps)))), i0, i1)
            # PREFER THE LATEST run, not the longest. A curve can be flat
            # BEFORE the elbow as well as after it, and the pre-elbow plateau
            # is both earlier and often wider -- `graphs/path` n=10
            # `additive_strong` selected [1,23] at lam=0.99936 against a true
            # tail lam=0.97335. The asymptotic rate is the one nearest the
            # floor, so ties break on lateness first and width second.
            if best is None or (i1, i1 - i0) > (best[3], best[3] - best[2]):
                best = cand
    return best


def analyse(fam, rows, n, gates_per_layer, q=2):
    """ `(lam, A)` per notion, plus depth-to-reach in GATES PER SITE.

    The unit is the table's: (total gate count)/n. A graph layer is ONE gate,
    so gates per site is `T * gates_per_layer / n`. Reporting a depth in
    layers here is how a factor of `n` enters a cross-family claim.
    """
    depths = [r['depth'] for r in rows]
    floor = FLOOR_FACTOR * N.row_functional_floor(n)
    res = {}
    for k in TARGET + GATE:
        vals = [r[k] for r in rows]
        p = plateau(depths, vals, floor)
        if p is None:
            res[k] = {'status': 'no plateau inside the floor', 'floor': floor}
            continue
        lam, A, i0, i1 = p
        rate = -np.log(lam)                      # per layer == per gate here
        per_site = rate * n / gates_per_layer    # per gate-per-site
        res[k] = {
            'lambda_per_layer': lam,
            'amplitude': A,
            'minus_ln_lambda_times_n_over_g': float(per_site),
            'coefficient_gates_per_site': float(1.0 / per_site),
            'plateau_depths': [depths[i0], depths[min(i1, len(depths) - 1)]],
            'plateau_width': i1 - i0,
            'floor': floor,
        }
        if k == 'anticoncentration':
            res[k]['eigenvalue_gate'] = eigenvalue_gate(fam, n, q, lam)

    # DIAGNOSTIC, NOT A GATE. It is a reasonable semi-empirical expectation
    # that the notions share a decay rate -- they are readouts on one kernel --
    # but it is NOT established: a functional with negligible overlap on the
    # subdominant mode decays at the next one instead, and a max-type readout
    # can be carried by a different mode from an l^1 one. So this REPORTS the
    # spread and never marks a number untrustworthy on the strength of it.
    # What it is actually good for is the other direction: a large spread has
    # so far always meant an undecayed curve, which is checkable against the
    # exact data and is how `graphs/path` additive_strong was caught.
    lams = {k: v['lambda_per_layer'] for k, v in res.items()
            if 'lambda_per_layer' in v}
    if lams:
        ref = float(np.median(list(lams.values())))
        for k, v in lams.items():
            rel = abs(v - ref) / max(ref, 1e-300)
            res[k]['lambda_consistency'] = {
                'reference_lambda': ref,
                'relative_disagreement': rel,
                'agrees_within_2e-3': bool(rel <= 2e-3),
                'status': 'DIAGNOSTIC -- a semi-empirical expectation, not a '
                          'proved constraint; large spread has so far meant an '
                          'undecayed curve, but check against the exact data '
                          'rather than trusting this field',
            }
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--nmax', type=int, default=10)
    ap.add_argument('--nmin', type=int, default=4)
    ap.add_argument('--tmax', type=int, default=0,
                    help='0 = auto, scaled to the family rate')
    ap.add_argument('--q', type=int, default=2)
    ap.add_argument('--families', default=','.join(FAMILIES))
    ap.add_argument('--out', default=None)
    ap.add_argument('--reanalyse', default=None,
                    help='recompute `analysis` from the stored `curve` of an '
                         'existing output and rewrite it, without re-running '
                         'the kernels. An analysis fix must never cost a '
                         '190 s recompute.')
    args = ap.parse_args()

    if args.reanalyse:
        d = json.load(open(args.reanalyse))
        for fam, frec in d['families'].items():
            for n, rec in frec['n'].items():
                rec['analysis'] = analyse(fam, rec['curve'], int(n),
                                          GATES_PER_LAYER, d.get('q', 2))
        d['reanalysed_with'] = {'FLOOR_FACTOR': FLOOR_FACTOR,
                                'HEADROOM': HEADROOM}
        json.dump(d, open(args.reanalyse, 'w'), indent=1)
        print(f'reanalysed {args.reanalyse}')
        return

    fams = tuple(f.strip() for f in args.families.split(',') if f.strip())
    for f in fams:
        if f not in ALL_FAMILIES:
            raise SystemExit(f'unknown family {f!r}; have {ALL_FAMILIES}')

    t_start = time.time()
    payload = {
        'code_version': 1,
        'q': args.q,
        'A1_licensed': A1_LICENSED,
        'A1_status': A1_STATUS,
        'relative_strong': 'NOT COMPUTED HERE -- assigned separately',
        'spectral_gap': 'NOT RECOMPUTED -- closed form already in the table',
        'unit': 'gates per site = total gate count / n',
        'generated_by': 'families/graphs/notions_sweep.py',
        'interpreter': sys.executable,
        'python': platform.python_version(),
        'numpy': np.__version__,
        'families': {},
    }

    for fam in fams:
        ens = ensemble_for(fam)
        g = GATES_PER_LAYER
        fam_rec = {'layer_rule': ens.LAYER_RULE, 'gates_per_layer': g, 'n': {}}
        for n in range(args.nmin, args.nmax + 1, 2):
            gates = GATES_PER_LAYER
            # Auto depth from the family's OWN subdominant eigenvalue, which
            # is one cheap eigensolve. The previous generic formula was
            # family-blind and left `graphs/path` additive_strong at 0.51 --
            # undecayed -- after 138 layers, because path's rate per layer is
            # four times slower than complete's at the same n.
            if args.tmax:
                tmax = args.tmax
            else:
                lam0 = float(N.subdominant_modulus(
                    one_layer_kernel(fam, n, args.q)))
                tmax = int(min(700, 1.6 * np.log(1e8) / max(-np.log(lam0),
                                                            1e-9)))
            t0 = time.time()
            rows = curves(fam, n, args.q, tmax)
            dt = time.time() - t0
            fam_rec['n'][str(n)] = {
                'gates_per_layer': gates,
                'tmax': tmax,
                'cost_seconds': round(dt, 3),
                'analysis': analyse(fam, rows, n, gates, args.q),
                'curve': rows,
            }
            print(f'  {fam:9s} n={n:2d}  T<={tmax:3d}  {dt:7.2f}s')
            sys.stdout.flush()
        payload['families'][fam] = fam_rec

    payload['cost_seconds'] = round(time.time() - t_start, 3)
    out = args.out or os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                   'notions_sweep.json')
    with open(out, 'w') as fh:
        json.dump(payload, fh, indent=1)
    print(f'total {payload["cost_seconds"]}s -> {out}')


if __name__ == '__main__':
    main()
