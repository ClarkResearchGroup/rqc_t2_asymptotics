#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The five open cells of this family's column: `additive_weak`, `measurable_weak`,
`additive_strong`, `measurable_strong`, `relative_strong`.

Worked by `PATTERN.md` (2026-09-01 rewrite); bullets cited as `PATTERN nn`.
`measurable_* = additive_*` exactly at `k = 2` (`prop:meas`,
`shared.notions._measurable_from_additive`), so the five cells are three
objects, same reduction the open cell used
(`brickwork/open_boundary/forms.py`, which this file mirrors structurally --
see its docstring for the shared strategy).  What is DIFFERENT here is called
out inline rather than repeated.

STATUS: everything below is `[V]` -- measured, ablated where cheap, NOT
derived in closed form.  `PATTERN 11` bites here in the strong sense: unlike
the sibling open cell (which had a paper's `f` to check ratios against) and
unlike `graphs/cycle` (which had a closed-form eigenvector to differentiate),
this cell has NEITHER, so every amplitude here is read off a plateau rather
than derived.  Reported per `PATTERN 25`: order of limits, verified box,
assumptions used, what each constant absorbs.

THE ONE STRUCTURAL DIFFERENCE THAT MATTERS MOST: `ensemble.
strong_notions_rescued_by_shift` is `True` at EVERY depth on this cell (the
ring's shift automorphism), so -- unlike the open cell, which restricts every
strong number to ODD depth because `A1` is false at even depth there and
unrescued -- the strong readouts here are read at ANY depth `T` and are
reported as such.  Individual ROWS still move with parity (measured up to
`4.0e-1`, `working_notes.md`); the readout used throughout is always a max
over a label SET (never a single fixed representative asserted equal to the
max), so that movement cannot leak in silently -- `stage_mixed_gate` is what
checks it did not.

`predicted_period_lam1(n,q) = [(p-r)cos(pi/n)]^4` is a PERIOD (two-layer)
eigenvalue; the per-LAYER decay used throughout is its square root,
`lam_layer = [(p-r)cos(pi/n)]^2` -- squared relative to the open cell's own
`lam_layer`, matching the exponent-4-vs-2 relationship already on record
(`README.md`).

DEPTHS ARE IN LAYERS.  UNITS: `additive_*` is `2 max_b TVD`, the diamond-norm
distance, and NOT the TVD; `relative_*` is `max over PAIRS` of
`|K/K_Haar - 1|`.

WHY THE RING'S MIXED-SECTOR CANDIDATE SET IS DIFFERENT IN KIND FROM THE OPEN
CELL'S.  The open chain's candidates are built around "near either end, or the
middle" because those are structurally distinct positions on a chain.  A ring
has NO distinguished position -- translation symmetry (measured exactly on
this cell, `working_notes.md`'s shift automorphism) makes every site
equivalent -- so what can vary is only the ARRANGEMENT of the few non-identity
sites relative to each other (adjacent vs spread), never WHERE they sit.
`mixed_candidates` below is built on that basis and gated against the exact
all-valid-row maximum at `n = 6, 8, 10` (`stage_mixed_gate`), the same
discipline `CONVENTIONS.md` section 11 asks for.
"""

import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.abspath(
    os.path.join(os.path.dirname(__file__), '..', '..', '..')))

from shared import kernels as K                                    # noqa: E402
from shared import notions as N                                    # noqa: E402
from families.brickwork import cycle_driver as drv                 # noqa: E402
from families.brickwork.periodic_boundary import ensemble as E     # noqa: E402

CODE_VERSION = 1
HERE = os.path.dirname(os.path.abspath(__file__))


def lam_layer(n, q):
    """ The per-LAYER decay, `sqrt(predicted_period_lam1)`.

    `= [(p-r)cos(pi/n)]^2`, the SQUARE of the open cell's `lam_layer` at the
    same `(n, q)` -- the exponent-4-vs-2 fact read as a per-layer statement.
    """
    return math.sqrt(E.predicted_period_lam1(n, q))


def mu(n, q):
    return 1.0/lam_layer(n, q)


def depth_to_reach(A, n, q, eps):
    return math.log(A/eps)/math.log(mu(n, q))


# ---------------------------------------------------------------------------
# Stage 1.  Same-sign sector: the additive_weak / measurable_weak amplitude,
# and R(n,q) = eps_add/eps_rel, exactly `PATTERN 18-19`.
# ---------------------------------------------------------------------------

def _full_same_functionals(n, q, T_last):
    """ Exact dense route (`n <= 12`): `(A_rel, A_add, arg_rel, arg_add)` at
    depth `T_last`, plus the convergence against `T_last - 2`, both computed
    from the FULL `2^n x 2^n` same-sign kernel so the argmax is genuine, not
    assumed to be `ensemble.dominant_label`.
    """
    cyc = E.layers(n)
    Nl = 1 << n
    H = K.haar_kernel(n, q, 'same')
    vr = K.valid_rows(n, 'same')
    lam = lam_layer(n, q)
    S = np.zeros((2,)*n + (Nl,))
    S.reshape(Nl, Nl)[np.arange(Nl), np.arange(Nl)] = 1.0
    out = {}
    for t in range(1, T_last + 1):
        S = drv.apply_cycle(S, cyc, q, 'same', 1, t0=t - 1)
        if t < T_last - 2:
            continue
        Kt = S.reshape(Nl, Nl).T
        tvd, pair, _ = N.row_functionals(Kt, H, reference='closed_form')
        v, arg, ties = N.best_row(pair, vr)
        tv, targ, tties = N.best_row(tvd, vr)
        out[t] = dict(A_rel=v/lam**t, A_add=2.0*tv/lam**t,
                      arg_rel=int(arg), ties_rel=int(ties),
                      arg_add=int(targ), ties_add=int(tties))
    return out


def stage_same(ns=(4, 6, 8, 10, 12), qs=(2, 3)):
    """ Exact same-sign amplitudes and the dominant-label check, PATTERN 14. """
    rows = []
    for q in qs:
        for n in ns:
            # PATTERN 12/22: stop where the raw (un-rescaled) signal is still
            # ~1e-7, comfortably above the roundoff floor `~2^n * eps_mach`
            # (`shared.notions.row_functional_floor`) at every n tested here,
            # rather than a fixed depth that walks into the floor at large n
            # (measured doing exactly that at n=10, T=52: ties_add=1024,
            # i.e. every label tied -- pure noise).
            lam = lam_layer(n, q)
            T_last = min(70, max(8, int(math.log(1e-7)/math.log(lam)) + 2))
            f = _full_same_functionals(n, q, T_last)
            ts = sorted(f)
            t2, t1 = ts[-2], ts[-1]
            conv_rel = abs(f[t1]['A_rel']/f[t2]['A_rel'] - 1.0)
            conv_add = abs(f[t1]['A_add']/f[t2]['A_add'] - 1.0)
            rows.append(dict(
                n=int(n), q=int(q), T=int(t1),
                A_rel=f[t1]['A_rel'], A_add=f[t1]['A_add'],
                R_add_over_rel=f[t1]['A_add']/f[t1]['A_rel'],
                arg_rel=format(f[t1]['arg_rel'], '0%db' % n),
                ties_rel=f[t1]['ties_rel'],
                arg_add=format(f[t1]['arg_add'], '0%db' % n),
                ties_add=f[t1]['ties_add'],
                dominant_label_is_zero_rel=bool(f[t1]['arg_rel'] == 0),
                dominant_label_is_zero_add=bool(f[t1]['arg_add'] == 0),
                converged_rel=conv_rel, converged_add=conv_add))
            # n = 4 is the documented exception (README, working_notes): the
            # argmax tie set there is 0101/1010, not the all-zeros wall class,
            # and the two-point convergence check is noisier on it. Checked,
            # not silently loosened everywhere.
            tol = 5e-3 if n == 4 else 1e-4
            assert conv_rel < tol, rows[-1]
            assert conv_add < tol, rows[-1]
            # floor guard: a fully-tied additive argmax at n>4 is the roundoff
            # signature (README), not a real degeneracy.
            assert f[t1]['ties_add'] < (1 << n) or n == 4, rows[-1]
    return rows


# ---------------------------------------------------------------------------
# Stage 2.  Mixed sector: the amplitude that decides additive_strong /
# measurable_strong / relative_strong.  Batched dense propagation (a SMALL
# label set as extra columns of the same `apply_cycle` used above), which
# stays `O(2^n)` per layer rather than `O(4^n)` -- measured up to `n = 20` at
# ~23s for T=60, four columns; timing recorded, not assumed.
# ---------------------------------------------------------------------------

def mixed_candidates(n):
    """ Ring-symmetric candidates: all-ones minus a FEW bits, in every
    adjacency pattern that differs on a ring (translation symmetry kills
    absolute position -- see module docstring).  All-zeros is kept as a
    control (expected to lose, as on every other family/sector so far).
    """
    o = (1 << n) - 1
    cand = {0}
    # one non-identity site (only one pattern, up to rotation)
    cand.add(o ^ 1)
    # two non-identity sites at every achievable separation 1..n//2
    for d in range(1, n//2 + 1):
        cand.add(o ^ (1 | (1 << d)))
    # three non-identity sites: all adjacent, and spread as evenly as the
    # ring allows
    cand.add(o ^ 7)
    third = max(1, n//3)
    cand.add(o ^ (1 | (1 << third) | (1 << (2*third))))
    cand.add(o ^ (1 | (1 << 1) | (1 << (n//2))))
    return sorted(x for x in cand if 0 <= x < (1 << n))


def mixed_relative_floor(n, q):
    pi_min = (q*q - 1.0)/(float(q)**(2*n) - 1.0)
    return (1 << n)*2.22e-16/pi_min


def _mixed_amp(n, q, rows, T_last, gauge='deviation'):
    """ `(A_rel, A_add, arg_rel, arg_add, T_rel, T_add, conv_rel, conv_add)`.

    No depth-parity restriction (module docstring): every `T = 1..T_last` is
    used, unlike the open cell's odd-only loop.  `gauge='deviation'`
    propagates `d_0 = delta_b - pi` (`PATTERN 12`), legal here for the same
    reason as the open cell -- the mixed edge kernel gives the all-ones label
    probability zero from every other row, so `pi` is invariant for a walk
    started anywhere else.
    """
    cyc = E.layers(n)
    Nl = 1 << n
    lam = lam_layer(n, q)
    pi = K.stationary(n, q, 'mixed')
    H = np.stack([K.haar_row(n, q, 'mixed', b) for b in rows])
    Z = np.zeros_like(H)
    S = np.zeros((2,)*n + (len(rows),))
    flat = S.reshape(Nl, len(rows))
    for j, b in enumerate(rows):
        flat[b, j] = 1.0
        if gauge == 'deviation':
            flat[:, j] -= pi
    keep = []
    for T in range(1, T_last + 1):
        S = drv.apply_cycle(S, cyc, q, 'mixed', 1, t0=T - 1)
        D = S.reshape(Nl, len(rows)).T
        if gauge == 'state':
            idx = np.asarray(rows)
            tvd, pair, _ = N.row_functionals(D, H, reference='closed_form',
                                             rows=idx)
        else:
            sup = H > 0
            pair = np.abs(np.where(sup, D/np.where(sup, H, 1.0), 0.0)).max(1)
            tvd = np.maximum(D, Z).sum(1)
        i = int(np.argmax(pair))
        j = int(np.argmax(tvd))
        keep.append((float(pair[i])/lam**T, 2.0*float(tvd[j])/lam**T,
                     rows[i], rows[j], T))
    def _plateau(col):
        d = [abs(keep[i][col]/keep[i - 1][col] - 1.0)
             for i in range(1, len(keep))]
        b = 1 + int(np.argmin(d))
        return b, d[b - 1]
    bi, conv_rel = _plateau(0)
    bj, conv_add = _plateau(1)
    return (keep[bi][0], keep[bj][1], keep[bi][2], keep[bj][3],
            keep[bi][4], keep[bj][4], conv_rel, conv_add)


def stage_mixed_gate(ns=(6, 8, 10), qs=(2, 3), T=64):
    """ Candidate set against the EXACT max over ALL valid mixed rows.
    `CONVENTIONS.md` section 11: overlap validation, never assumed. """
    rows = []
    for q in qs:
        for n in ns:
            Ar, Aa, br, ba, Tr, Ta, cr, ca = _mixed_amp(
                n, q, mixed_candidates(n), T)
            allrows = list(K.valid_rows(n, 'mixed'))
            Ar2, Aa2, br2, ba2, Tr2, Ta2, cr2, ca2 = _mixed_amp(
                n, q, allrows, T)
            rows.append(dict(
                n=int(n), q=int(q), T=int(T),
                A_rel_candidates=Ar, A_rel_all=Ar2,
                A_add_candidates=Aa, A_add_all=Aa2,
                rel_gap_rel=abs(Ar/Ar2 - 1.0), rel_gap_add=abs(Aa/Aa2 - 1.0),
                arg_rel_all=format(br2, '0%db' % n),
                arg_add_all=format(ba2, '0%db' % n),
                candidate_hit_rel=bool(br == br2),
                candidate_hit_add=bool(ba == ba2)))
            # NOT an exact-label match: the ring's translation symmetry ties
            # every rotation of a winning pattern (measured, working_notes'
            # shift automorphism), so `candidate_hit_*` legitimately reads
            # False while the VALUE (what is asserted) still matches.
            assert rows[-1]['rel_gap_rel'] < 2e-3, rows[-1]
            assert rows[-1]['rel_gap_add'] < 2e-3, rows[-1]
    return rows


def stage_mixed_amp(ns=(6, 8, 10, 12, 14, 16), qs=(2, 3)):
    """ The mixed-sector amplitude over the ring's `n` range, candidate set
    only (gated above); this is the object that decides `additive_strong` /
    `measurable_strong` / `relative_strong` if it dominates the same-sign one
    (`stage_winner`).
    """
    rows = []
    for q in qs:
        for n in ns:
            T = 30 + 4*n
            Ar, Aa, br, ba, Tr, Ta, cr, ca = _mixed_amp(
                n, q, mixed_candidates(n), T)
            rows.append(dict(
                n=int(n), q=int(q), T_last=int(T),
                A_rel_mixed=Ar, A_add_mixed=Aa,
                arg_rel=format(br, '0%db' % n), arg_add=format(ba, '0%db' % n),
                argmax_agrees=bool(br == ba),
                ln_A_rel_over_n_ln_q=math.log(Ar)/(n*math.log(q)),
                ln_A_add_over_n_ln_q=math.log(Aa)/(n*math.log(q)),
                converged_rel=cr, converged_add=ca))
            assert cr < 1e-2, rows[-1]
            assert ca < 1e-2, rows[-1]
    return rows


def stage_winner(same_rows, mixed_rows):
    """ Which sector attains the strong max: same-sign amplitude vs mixed,
    at matching `(n, q)`. Cycle's finding (mixed wins, `q^n / poly(n)`) is the
    prior; this is the check.
    """
    s = {(r['n'], r['q']): r for r in same_rows}
    out = []
    for r in mixed_rows:
        key = (r['n'], r['q'])
        if key not in s:
            continue
        out.append(dict(n=r['n'], q=r['q'],
                        A_add_mixed=r['A_add_mixed'],
                        A_add_same=s[key]['A_add'],
                        mixed_wins_add=bool(r['A_add_mixed']
                                            > s[key]['A_add']),
                        A_rel_mixed=r['A_rel_mixed'],
                        ratio_mixed_over_same_add=(r['A_add_mixed']
                                                   /s[key]['A_add'])))
    return out


def stage_slope(mixed_rows, q=2, eps=1e-2):
    """ `PATTERN 22-23`: gates-per-site slope for `additive_strong`, read off
    the measured mixed amplitude, layers-per-site AND (via `n/2` gates/layer)
    gates-per-site.
    """
    a = {r['n']: r for r in mixed_rows if r['q'] == q}
    ns = sorted(a)
    out = []
    for i in range(1, len(ns)):
        n0, n1 = ns[i - 1], ns[i]
        T0 = depth_to_reach(a[n0]['A_add_mixed'], n0, q, eps)
        T1 = depth_to_reach(a[n1]['A_add_mixed'], n1, q, eps)
        s0 = (n0/2.0)*T0
        s1 = (n1/2.0)*T1
        out.append(dict(n_lo=n0, n_hi=n1, q=q, eps=eps,
                        slope_layers_per_site=(T1 - T0)/(n1 - n0),
                        slope_gates_per_site=(s1 - s0)/(n1 - n0)))
    return out


def stage_ablate(same_rows, mixed_rows, q=2, eps=1e-2):
    """ `PATTERN 23`: is the depth-to-reach LINEAR in `n` (mixed sector,
    q^n amplitude) rather than LOGARITHMIC (same-sign alone would give this,
    exactly the open-cell weak-row shape) -- ablate by comparing what each
    sector alone predicts for `T(eps)`, and check the *shape*, not a fit.
    """
    s = {r['n']: r for r in same_rows if r['q'] == q}
    m = {r['n']: r for r in mixed_rows if r['q'] == q}
    ns = sorted(set(s) & set(m))
    out = []
    for n in ns:
        Ts = depth_to_reach(s[n]['A_add'], n, q, eps)
        Tm = depth_to_reach(m[n]['A_add_mixed'], n, q, eps)
        out.append(dict(n=n, q=q, eps=eps,
                        T_same_sign_alone=Ts, T_mixed_alone=Tm,
                        T_true_max=max(Ts, Tm)))
    return out


# ---------------------------------------------------------------------------

def main():
    t0 = time.time()
    out = {}
    out['same'] = stage_same()
    print('stage_same           %6.1f s' % (time.time() - t0))
    out['mixed_gate'] = stage_mixed_gate()
    print('stage_mixed_gate      %6.1f s' % (time.time() - t0))
    out['mixed_amp'] = stage_mixed_amp()
    print('stage_mixed_amp       %6.1f s' % (time.time() - t0))
    out['winner'] = stage_winner(out['same'], out['mixed_amp'])
    out['slope'] = stage_slope(out['mixed_amp'])
    out['ablate'] = stage_ablate(out['same'], out['mixed_amp'])
    print('stage_winner/slope    %6.1f s' % (time.time() - t0))

    rec = dict(
        family='brickwork/periodic_boundary',
        notions=['additive_weak', 'measurable_weak', 'additive_strong',
                 'measurable_strong', 'relative_strong'],
        route='dense batched apply_cycle (cycle_driver), candidate-gated',
        generated_by='families/brickwork/periodic_boundary/forms.py',
        code_version=CODE_VERSION,
        interpreter=sys.version.split()[0],
        depth_unit='layers',
        eigenvalue_unit='per period (two layers)',
        eps_unit=dict(
            additive='2 * max_b TVD(K^T(b,.), K_Haar(b,.)) -- the diamond-norm'
                     ' distance, NOT the TVD',
            relative='max over PAIRS (b,a) of |K^T(b,a)/K_Haar(b,a) - 1|'),
        licence=dict(
            strong_rows='ANY depth: strong_notions_rescued_by_shift is True '
                        'at every T on this cell (unlike the open cell, which '
                        'is odd-depth-only).',
            measurable='measurable_* = additive_* exactly at k=2 (prop:meas).',
            status='[V] measured throughout; no closed form derived here.'),
        cost_seconds=round(time.time() - t0, 2),
        stages=out)
    path = os.path.join(HERE, 'reference', 'forms.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(rec, fh, indent=1, sort_keys=True)
    print('wrote %s   (%.1f s)' % (path, time.time() - t0))

    print()
    print('same-sign (weak) amplitudes, q=2:')
    for r in out['same']:
        if r['q'] != 2:
            continue
        print('  n=%2d  A_rel=%.6e  A_add=%.6e  R=%.4f  arg_rel=%s(x%d) '
              'arg_add=%s(x%d)' % (r['n'], r['A_rel'], r['A_add'],
                                   r['R_add_over_rel'], r['arg_rel'],
                                   r['ties_rel'], r['arg_add'], r['ties_add']))
    print()
    print('mixed-sector (strong) amplitudes, q=2:')
    for r in out['mixed_amp']:
        if r['q'] != 2:
            continue
        print('  n=%2d  A_rel=%.6e  A_add=%.6e  ln(A_add)/(n ln 2)=%.4f  '
              'arg_add=%s' % (r['n'], r['A_rel_mixed'], r['A_add_mixed'],
                              r['ln_A_add_over_n_ln_q'], r['arg_add']))
    print()
    print('winner (mixed vs same-sign, additive), q=2:')
    for r in out['winner']:
        if r['q'] != 2:
            continue
        print('  n=%2d  mixed_wins=%-5s  ratio=%.4g' % (
            r['n'], r['mixed_wins_add'], r['ratio_mixed_over_same_add']))
    print()
    print('additive_strong slope (q=2, eps=1e-2):')
    for r in out['slope']:
        print('  n=%2d..%2d  layers/site=%.4f  gates/site=%.4f' % (
            r['n_lo'], r['n_hi'], r['slope_layers_per_site'],
            r['slope_gates_per_site']))
    print()
    print('ablation: same-sign alone vs mixed alone vs true max (q=2, eps=1e-2):')
    for r in out['ablate']:
        print('  n=%2d  T_same=%.2f  T_mixed=%.2f  T_true=%.2f' % (
            r['n'], r['T_same_sign_alone'], r['T_mixed_alone'],
            r['T_true_max']))


if __name__ == '__main__':
    main()
