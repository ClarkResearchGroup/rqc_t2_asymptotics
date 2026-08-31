#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 1 for `graphs/star`: exact curves, far enough out in `n` for
asymptotics to be visible.  No approximation anywhere in this file.

ROUTE: the `Stab(b)` orbit chain of `reduced.py`, gated by `gate_reduced.py`
before any number here was recorded.  `2n` distinct rows, `2(h+1)(n-h)` states
each, so `O(n^3)` state-updates per depth for the whole family.

GAUGE: the RATIO deviation, carried and reprojected every step (`PATTERN.md`
0.6 item 6).  With `u = R_b/pi - 1`, reversibility (`A6`) gives `u -> K u`, and
in orbit coordinates that is `U -> Q U` with the SAME `Q` the mass recursion
uses on the other side -- so the two directions share no code path and
`stage_verify` checks them against each other and against the dense `2^n` route.
The reprojection is `U -= <Pi, U>`.

WHAT IS READ OFF ONE RECURSION:

    relative_weak(T)  = max over b, over orbits C, |U_b[C]|      -- EXACT
    anticoncentration = U_{b=0}[(0,0,0)]
    additive_weak(T)  = 2 max_b sum_C (Pi[C] U_b[C])^+

AUDITOR F40 IS FIXED HERE (2026-08-30).  The argmax used to be recorded at ONE
depth, `round(relative_weak@0.01)`, while `theory_working_notes.tex` states the leader claim
over `eps in [1e-3, 1e-1]` -- so a routine re-run regenerated a JSON that could
not see what the document said.  Now: the argmax, the runner-up label, THE
RUNNER-UP'S RATIO TO THE LEADER and the depth it was read at, for BOTH the
relative and the additive readout, at EACH of the three eps.  The additive
argmax is recorded because `PATTERN.md` C 2.1-2.2 says it is a different claim
about a different function; `additive.py` is where that claim is worked.

**`relative_weak` here is the true max over label PAIRS, not the diagonal
collapse.**  The orbit route carries the whole row, so the `4^n` pair max costs
nothing extra and `A1''` is never invoked.  That matters: `PATTERN.md` 0.2 says
the collapse needs `A1'' + A6 + A7` and that "same-sign, therefore collapsed" is
not a licence.  Here the licence is not needed.  `stage_verify` reports the
diagonal too, so the collapse is TESTED on this family rather than assumed.

`b`'s own orbit is `(cb, h, 0)`, whose multiplicity is `C(h,h) C(n-1-h,0) = 1` --
a SINGLETON.  So every diagonal quantity is read off the reduced route with no
multiplicity in it at all, which removes the 0.6 item 3 hazard from the
diagonal notions specifically.

Run: python families/graphs/star/phase1.py [nmax]
"""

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
from families.graphs.star import ensemble, reduced                 # noqa: E402

#: THE SUPPORT TEST IS THE EXACT-ZERO ONE HERE, AND THAT IS NOT A RELAXATION.
#: `PATTERN.md` 0.6 item 2 says to test support with a RELATIVE tolerance rather
#: than a bare `> 0` -- and says why in the same breath: *"a reference row
#: computed from traces places its exact zeros at +/-1e-17; closed-form
#: references have exact zeros and are safe."*  `reduced.orbit_haar` is a closed
#: form whose off-parity entries are assigned exactly `0.0`, so it is the safe
#: case, and the relative test is the WRONG one for it.
#:
#: MEASURED COST OF GETTING THIS BACKWARDS, because I did, and it produced a
#: plausible wrong answer rather than an error.  With a relative tolerance of
#: `1e-12` the mask starts deleting GENUINE support once
#: `pi_min/pi_max ~ ((q-1)/(q+1))^n` falls below it, i.e. `n > ~25` at `q = 2`.
#: At `n = 40` it kept 363 of the 414 same-parity orbits, and the reported pair
#: max was attained at an orbit with `Pi/Pi_max = 2.4e-12` -- sitting ON the
#: cliff.  The number changed, the leader label changed, and nothing raised.
#:
#: `shared.notions.row_functionals` uses the same relative form
#: (`H > SUPPORT_TOL * max(H)`), so the DENSE route has the same defect above
#: `n ~ 25`.  It is invisible below that, which is exactly where the dense route
#: can be gated.  Reported upward as a shared-layer finding; not patched here.
SUPPORT_REL_TOL = 0.0            # exact zeros: see above

#: The star's float64 dynamic-range budget, which is the resource this family
#: actually runs out of (archivist 2026-08-30: our repo has no vocabulary for
#: it).  `Pi[(cb, h, 0)] ~ 2 * 3^-h / (4/3)^n`, so the ratio gauge starts at
#: `1/Pi ~ 10^(0.6 n)` and overflows float64 near `n ~ 510`.  Asserted, with the
#: resource NAMED, rather than left to produce `inf/inf = nan` and a silent
#: wrong crossing depth.
PI_MIN_FLOOR = 1e-290


class DynamicRangeExceeded(OverflowError):
    """ The reference measure has reached the bottom of float64.

    NOT a time wall and NOT a memory wall.  Raised so that a run which hits it
    says so instead of returning NaN-poisoned thresholds.
    """

#: Above this `n` the max over rows is taken over a DOCUMENTED SUBSET of leaf
#: weights rather than all `n` of them -- the middle `h` cost `O(n^2)` states
#: each and the leader has been at an extreme `h` at every `n` measured.  Every
#: record carries `h_set` saying which was used, so a number taken on the subset
#: can never be read as a full max.
NFULL = 60


def row_curve(n, q, sector, cb, h, depths):
    """ `(pair, diagonal, tvd)` at each depth, for one row `b`. """
    Q = reduced.orbit_chain_sparse(n, q, sector, h)
    Pi = reduced.orbit_haar(n, q, sector, cb, h)
    idx, _ = reduced.orbit_index(n, h)
    home = idx(cb, h, 0)
    if Pi[Pi > 0].min() < PI_MIN_FLOOR:
        raise DynamicRangeExceeded(
            f'n={n} h={h}: smallest positive reference mass '
            f'{Pi[Pi > 0].min():.3e} is below the float64 floor. This is the '
            f'DYNAMIC RANGE resource, not time and not memory.')
    supp = Pi > SUPPORT_REL_TOL*Pi.max()
    if not supp[home]:
        # the mixed sector's absorbing all-ones row: Pi = delta_b, and the row
        # never moves.  Contributes exactly 0 to every functional (0.6 item 5).
        return {t: (0.0, 0.0, 0.0) for t in depths}
    U = np.where(supp, -1.0, 0.0)
    U[home] = 1.0/Pi[home] - 1.0
    out, dmax = {}, max(depths)
    for t in range(1, dmax + 1):
        U = Q @ U
        U -= float(Pi @ U)
        U = np.where(supp, U, 0.0)
        if t in depths:
            w = Pi*U
            out[t] = (float(np.abs(U[supp]).max()), float(U[home]),
                      float(np.maximum(w, 0.0).sum()))
    return out


def leaf_weights(n, subset=None):
    """ Which `h` to evaluate.  `None` means ALL of them, which is what
    establishes a leader rule; a subset is a DOCUMENTED restriction of the max,
    never a silent default -- every record says which it used. """
    if subset is None:
        return list(range(n))
    s = sorted({0, 1, 2, n//2, n - 3, n - 2, n - 1})
    return [h for h in s if 0 <= h <= n - 1]


def family_curve(n, q, sector, depths, subset=None):
    """ Every distinct row: `(cb, h)` for `cb in {0,1}`, `h in 0..n-1`. """
    rows = {}
    for cb in (0, 1):
        for h in leaf_weights(n, subset):
            rows[(cb, h)] = row_curve(n, q, sector, cb, h, depths)
    out = {}
    for t in depths:
        pair = {k: v[t][0] for k, v in rows.items()}
        diag = {k: v[t][1] for k, v in rows.items()}
        tvd = {k: v[t][2] for k, v in rows.items()}
        bp = max(pair, key=lambda k: pair[k])
        bd = max(diag, key=lambda k: diag[k])
        tie_p = sum(1 for k in pair
                    if abs(pair[k] - pair[bp]) <= 1e-9*abs(pair[bp]))
        # F40: the RUNNER-UP RATIO, not the tie count, is what says whether an
        # argmax is robust.  `TIE_TOL = 1e-12` reports `tie count 1` on a
        # runner-up at `0.99937` of the leader (n=12, T=137), which is the
        # near-degeneracy the leader claim actually rests on.
        rup = sorted(pair, key=lambda k: -pair[k])[1]
        ba = max(tvd, key=lambda k: tvd[k])
        rua = sorted(tvd, key=lambda k: -tvd[k])[1]
        out[t] = {
            'relative_weak': pair[bp], 'argmax_pair': list(bp),
            'tie_count_pair': tie_p,
            'runner_up_pair': list(rup),
            'runner_up_ratio_pair': (pair[rup]/pair[bp]) if pair[bp] > 0
                                    else None,
            'diagonal_max': diag[bd], 'argmax_diagonal': list(bd),
            'collapse_ratio': (pair[bp]/diag[bd]) if diag[bd] > 0 else None,
            'anticoncentration': diag[(0, 0)],
            # `additive_weak` gets its own argmax record.  `PATTERN.md` C
            # 2.1--2.2: it is a DIFFERENT claim about a DIFFERENT function and
            # reusing the relative-error label is the likeliest error in
            # reusing that playbook.  See `additive.py` and, in
            # `theory_working_notes.tex`, the subsection on the additive label
            # claim as a claim distinct from the amplitude leader.
            'additive_weak': 2.0*max(tvd.values()),
            'argmax_additive': list(ba),
            'runner_up_additive': list(rua),
            'runner_up_ratio_additive': (tvd[rua]/tvd[ba]) if tvd[ba] > 0
                                        else None,
        }
    return out


def stage_verify(n, q, sector, depths):
    """ The reduced curves against the dense `2^n` route, through
    `shared.notions.row_functionals` -- a different code path from either. """
    L = 1 << n
    S = np.eye(L).reshape((2,)*n + (L,))
    H = K.haar_kernel(n, q, sector)
    got = []
    red = family_curve(n, q, sector, depths)
    for t in range(1, max(depths) + 1):
        S = K.apply_layer(S, ensemble.layers(n), q, sector)
        if t not in depths:
            continue
        Kt = S.reshape(L, L).T
        tvd, pair, diag = N.row_functionals(Kt, H)
        got.append({
            'n': n, 'sector': sector, 'depth': t,
            'd_relative': abs(float(pair.max()) - red[t]['relative_weak']),
            'd_anticonc': abs(float(Kt[0, 0]/H[0, 0] - 1.0)
                              - red[t]['anticoncentration']),
            'd_additive': abs(2.0*float(tvd.max()) - red[t]['additive_weak']),
            'tol': 64.0*N.row_functional_floor(n),
        })
        got[-1]['pass'] = bool(max(got[-1]['d_relative'], got[-1]['d_anticonc'],
                                   got[-1]['d_additive']) <= got[-1]['tol'])
    return got


def depth_to_reach(curve, key, eps):
    """ Fractional depth at which `curve[key]` first falls to `eps`, by linear
    interpolation in `log(value)` vs `T` -- the deliverable's currency is layers
    and an integer crossing quantises the very thing being differenced. """
    ts = sorted(curve)
    vs = [curve[t][key] for t in ts]
    for i in range(1, len(ts)):
        if vs[i] <= eps < vs[i - 1]:
            a, b = np.log(vs[i - 1]), np.log(vs[i])
            f = (np.log(eps) - a)/(b - a)
            return float(ts[i - 1] + f*(ts[i] - ts[i - 1]))
    return None


def main():
    q = 2
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    NMIN = int(os.environ.get('NMIN', 6))
    NS = [n for n in list(range(6, 41)) + [44, 48, 52, 56, 60, 68, 80, 96,
                                           112, 128, 160, 192, 224, 256, 320,
                                           384, 448, 512]
          if NMIN <= n <= nmax]
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
    os.makedirs(outdir, exist_ok=True)

    with cap.capped(560):
        ver = []
        for n in ([] if os.environ.get('SKIP_VERIFY') else (6, 8)):
            ver += stage_verify(n, q, 'same', [1, 2, 3, 4, 5, 6])
        for r in ver:
            print('[verify]', r)
        assert all(r['pass'] for r in ver), 'reduced curves disagree with dense'

        rows = []
        for n in NS:
            t0 = time.time()
            # depth budget: the gap is ~3/(4n), so the relaxation time is ~4n/3;
            # 12 relaxation times reaches well below 1e-3 at every n tested.
            Tmax = int(np.ceil(20*n)) + 40
            depths = list(range(1, Tmax + 1))
            subset = None if n <= NFULL else 'subset'
            c = family_curve(n, q, 'same', depths, subset=subset)
            rec = {'n': n, 'Tmax': Tmax, 'seconds': None,
                   'h_set': 'all' if subset is None else 'subset',
                   'h_values': leaf_weights(n, subset)}
            for eps in (1e-1, 1e-2, 1e-3):
                for key in ('relative_weak', 'anticoncentration',
                            'additive_weak'):
                    rec[f'{key}@{eps:g}'] = depth_to_reach(c, key, eps)
            # F40 FIXED HERE.  The argmax is now recorded at EACH of the
            # three eps targets, for BOTH readouts, with the depth it was read
            # at and the runner-up's ratio to the leader.  The old single-depth
            # keys are kept, unchanged in meaning, so nothing downstream moves;
            # what is new is that a claim stated over the window
            # `eps in [1e-3, 1e-1]` now has the window measured.
            for eps in (1e-1, 1e-2, 1e-3):
                for key, tag in (('relative_weak', 'pair'),
                                 ('additive_weak', 'additive')):
                    tr = rec[f'{key}@{eps:g}']
                    if tr is None:
                        continue
                    tk = int(round(tr))
                    rec[f'argmax_{tag}@{eps:g}'] = c[tk][f'argmax_{tag}']
                    rec[f'runner_up_{tag}@{eps:g}'] = c[tk][f'runner_up_{tag}']
                    rec[f'runner_up_ratio_{tag}@{eps:g}'] = \
                        c[tk][f'runner_up_ratio_{tag}']
                    rec[f'read_at_depth_{tag}@{eps:g}'] = tk
                    if tag == 'pair':
                        rec[f'tie_count_pair@{eps:g}'] = c[tk]['tie_count_pair']
            # kept for continuity: the single-depth record F40 was about
            tref = rec['relative_weak@0.01']
            if tref is not None:
                tk = int(round(tref))
                rec['argmax_pair'] = c[tk]['argmax_pair']
                rec['tie_count_pair'] = c[tk]['tie_count_pair']
                rec['argmax_diagonal'] = c[tk]['argmax_diagonal']
                rec['collapse_ratio'] = c[tk]['collapse_ratio']
            rec['seconds'] = time.time() - t0
            rows.append(rec)
            with open(os.path.join(outdir, os.environ.get('OUT', 'phase1.json')), 'w') as f:
                json.dump(rows, f, indent=1, sort_keys=True)
            g1 = (rec['relative_weak@0.01'] is not None
                  and rec['anticoncentration@0.01'] is not None)
            gap = (rec['relative_weak@0.01'] - rec['anticoncentration@0.01']
                   if g1 else float('nan'))
            print(f"n={n:4d} T_2design(1e-2)={rec['relative_weak@0.01']} "
                  f"T_anti(1e-2)={rec['anticoncentration@0.01']} "
                  f"gap={gap:.4f} argmax={rec.get('argmax_pair')} "
                  f"ties={rec.get('tie_count_pair')} "
                  f"collapse={rec.get('collapse_ratio')} "
                  f"{rec['seconds']:.1f}s")
            sys.stdout.flush()
    return 0


if __name__ == '__main__':
    sys.exit(main())
