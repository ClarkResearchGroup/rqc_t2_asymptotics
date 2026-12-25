#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Phase 3 for `graphs/path`: the seven non-`spectral_gap` notions, as depth curves,
in one place, with the tags and the ranges attached to every row.

WHAT IS DELIVERED, AND IN WHAT SHAPE.  Every one of these notions has the SAME
rate on this family and differs only in the amplitude:

    quantity(T)  =  A * lambda_1^T ,   lambda_1 = 1 - (1 - 2c cos(pi/n))/(n-1)
    T_reach(eps) =  ln(A/eps) / (-ln lambda_1)

with `c = q/(q^2+1)`.  `lambda_1` is exact at every `n` (`spectrum.py`); the
seven amplitudes are the seven entries of `AMPLITUDES` below, all of them
derived from ONE object -- the exact pointwise dominant eigenvector of
`wall_form.py` and its transport in `mixed_form.py` -- and all of them gated
against the exact curve at `n = 4, 6, 8`, `q = 2, 3`.

THE UNIT, ONCE, FOR EVERY ROW.  `eps_a = 2 max_b TVD`, the diamond-norm
distance, NOT the TVD.  `eps_r` and `anticoncentration` are multiplicative
deviations from the Haar row and carry no factor.  Every row carries `unit`
and `eps_unit` so a ratio between two of them can be read without guessing.

`measurable_* = additive_*` HERE AND ONLY AT `k = 2` (`prop:meas`); the
substitution happens in `additive._measurable_from_additive`, one line, and is
imported rather than repeated.

WHAT THE ROWS SAY THAT A TABLE OF NUMBERS WOULD NOT.  The scaling stage is the
main result: `-ln lambda_1 ~ (1-2c)/(n-1)`, so `T_reach` is
`(n-1)/(1-2c)` times `ln(A/eps)`, and the seven notions split by how `A` grows:

  * the three WEAK notions have `A` growing like `n` (`relative`,
    `anticoncentration`) or saturating (`additive`), so `T_reach = O(n ln n)`;
  * the four STRONG notions have `A` growing EXPONENTIALLY -- the mixed
    eigenvector is `~q^{L}` in the number of leading ones -- so
    `T_reach = O(n^2)`.

That separation is a statement about the family and not about the scheme, and
it is why the strong/weak distinction is not a constant factor here.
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

from families.graphs.path import additive as AD                    # noqa: E402
from families.graphs.path import mixed_form as MF                  # noqa: E402
from families.graphs.path import wall_form as WF                   # noqa: E402

EPS_TARGETS = (1e-1, 1e-2, 1e-3)

#: The largest `n` at which the `O(classes^2)` `l1` sweep of the mixed sector
#: is run.  Above it the additive-strong amplitude is not extrapolated, it is
#: absent -- `PATTERN.md` rule: a missing column is a missing column.
ADDITIVE_STRONG_N_MAX = 64


def handover_depth(n, q, tol=0.01):
    """ The depth above which the rank-1 same-sign form is within `tol`
    relative, from the leading LIVE competitor.

    `PATTERN.md` 2.5: use `ln(R_r/eta)/ln(lambda_1/lambda_{r+1})` with the true
    denominator, and note that the competitor here is `k = 3`, not `k = 2` --
    `u_2(b*) = 0` identically, because `b*` is reflection-symmetric and the
    even modes are reflection-antisymmetric (`wall_form`).  Using `lambda_2`
    would overstate this depth.
    """
    lab, _, _, _ = WF.argmax_label(n, q, 1, 0)
    bits = [(lab >> (n - 1 - i)) & 1 for i in range(n)]
    R = (WF.u_at(n, q, bits, 3, 0)/WF.u_at(n, q, bits, 1, 0))**2
    return float(np.log(max(R, tol)/tol)
                 / np.log(WF.lam(n, q, 1)/WF.lam(n, q, 3)))


def _weak_max(fn, n, q):
    """ Over BOTH parity blocks, because the same-sign sector is their union
    and the deliverable is the max over it (`A7`). Returns `(value, parity)`. """
    v0, v1 = fn(n, q, 1, 0), fn(n, q, 1, 1)
    return (v0, 0) if v0 >= v1 else (v1, 1)


#: The three notions that need only `wall_form.py`.  Named so `weak_only=True`
#: is a claim about WHICH NOTIONS, not about which module happens to be cheap.
WEAK_NOTIONS = ('relative_weak', 'additive_weak', 'anticoncentration',
                'measurable_weak')


def amplitudes(n, q, weak_only=False):
    """ The seven amplitudes at `(n, q)`, each with where it is attained.

    Keys are the notion names of `CONVENTIONS.md` section 5.  `None` means the
    licensed route does not reach this `n`; it is never a filled-in guess.

    `weak_only=True` returns the four `WEAK_NOTIONS` and NEVER ENTERS THE MIXED
    SECTOR.  That is not an optimisation: the mixed route carries `q^{2n}` and
    `q^{n-1}` explicitly, so it hits a float64 dynamic-range wall (and, before
    `class_mass` was rewritten, an `OverflowError` on a Python int) at
    `q = 5, n >= 110` -- which made the WEAK amplitudes unreachable at exactly
    the `(n, q)` the asymptotics need, for a reason that has nothing to do with
    them.  A caller that wants the weak rows should not be able to be stopped
    by the strong ones.
    """
    out = {}
    a_rel, p_rel = _weak_max(lambda n, q, k, p: WF.amp_relative(n, q, k, p),
                             n, q)
    lab, peak, ties, unit = WF.argmax_label(n, q, 1, p_rel)
    out['relative_weak'] = dict(
        A=a_rel, sector='same', parity=p_rel,
        argmax=format(lab, f'0{n}b'), ties=ties, tie_unit=unit,
        route='closed-form u_1 (wall_form), max over both parity blocks')

    a_add, p_add = _weak_max(lambda n, q, k, p: WF.amp_additive(n, q, k, p)[0],
                             n, q)
    lab_a, _, ties_a, unit_a = WF.argmax_label(n, q, 1, p_add)
    out['additive_weak'] = dict(
        A=a_add, sector='same', parity=p_add,
        argmax=format(lab_a, f'0{n}b'), ties=ties_a, tie_unit=unit_a,
        route='max_b|u_1| * E_pi|u_1| (wall_form), max over both parity blocks')

    out['anticoncentration'] = dict(
        A=WF.amp_anticoncentration(n, q), sector='same', parity=0,
        argmax=format(0, f'0{n}b'), ties=1,
        tie_unit='no label step -- the all-zeros label is fixed by definition',
        anti_over_relative=WF.anti_over_relative(n, q),
        route='u_1(0...0)^2 (wall_form)')

    if weak_only:
        out['measurable_weak'] = dict(out['additive_weak'])
        out['measurable_weak']['A'] = AD._measurable_from_additive(
            out['additive_weak']['A'])
        out['measurable_weak']['route'] = (
            out['additive_weak']['route']
            + ' | prop:meas at k=2 ONLY, applied in '
              'additive._measurable_from_additive')
        return out

    mx, tc, tl, cls = MF.amp_relative_strong(n, q)
    out['relative_strong'] = dict(
        A=max(mx, a_rel), sector='mixed' if mx >= a_rel else 'same',
        A_mixed=mx, A_same=a_rel,
        argmax=('the two single-zero labels at the ENDS of the chain, '
                f'{cls}, as (leading ones, trailing ones)'),
        ties=tl, tie_unit=MF.TIE_UNIT,
        route='rank-2 projector diagonal of the transported form (mixed_form)'
              '; sector max. Diagonal collapse licensed at every depth by '
              'cor:gramgaterule (edge_averaged is a mixture of Haar gates on '
              'disjoint supports, i.i.d. in depth)')

    if n <= ADDITIVE_STRONG_N_MAX:
        ad = MF.amp_additive_strong(n, q)
        out['additive_strong'] = dict(
            A=max(ad['value'], a_add),
            sector='mixed' if ad['value'] >= a_add else 'same',
            A_mixed=ad['value'], A_same=a_add,
            argmax=str(ad['argmax_classes']), ties=ad['ties_labels'],
            tie_unit=ad['tie_unit'],
            mean_residual=ad['mean_residual'],
            route='rank-2 l1 amplitude max_b E_pi|u_sym(b)u_sym + '
                  'u_anti(b)u_anti| (mixed_form); sector max')
    else:
        out['additive_strong'] = None

    for weak, strong in (('additive_weak', 'measurable_weak'),
                         ('additive_strong', 'measurable_strong')):
        src = out[weak]
        if src is None:
            out[strong] = None
        else:
            out[strong] = dict(src)
            out[strong]['A'] = AD._measurable_from_additive(src['A'])
            out[strong]['route'] = (src['route']
                                    + ' | prop:meas at k=2 ONLY, applied in '
                                      'additive._measurable_from_additive')
    return out


def rows(ns=(4, 6, 8, 10, 12, 16, 24, 32, 48, 64, 96, 128), qs=(2, 3)):
    """ One record per `(notion, n, q)`, in the schema of `CONVENTIONS.md` 7. """
    out = []
    for q in qs:
        for n in ns:
            lam1 = WF.lam(n, q, 1)
            rate = -np.log(lam1)
            for notion, a in amplitudes(n, q).items():
                if a is None:
                    out.append(dict(
                        family='graphs/path', notion=notion, n=n, q=q,
                        value=None, sector=None,
                        route='not computed at this n -- the licensed route '
                              f'stops at n={ADDITIVE_STRONG_N_MAX}; NOT '
                              'extrapolated',
                        status='[open]', generated_by='deliverables.py',
                        code_version=1, tolerance=None))
                    continue
                r = dict(family='graphs/path', notion=notion, n=n, q=q,
                         sector=a['sector'], value=a['A'], amplitude=a['A'],
                         lambda_1=lam1, decay_rate_per_layer=float(rate),
                         argmax=a['argmax'], ties=a['ties'],
                         tie_unit=a['tie_unit'], route=a['route'],
                         generated_by='families/graphs/path/deliverables.py',
                         code_version=1, status='[D]', tolerance=1e-6,
                         unit=('eps_a = 2 max_b TVD (diamond-norm distance)'
                               if 'additive' in notion or 'measurable' in notion
                               else 'multiplicative deviation from the Haar '
                                    'row; no factor'),
                         eps_unit=('2*TVD' if 'additive' in notion
                                   or 'measurable' in notion else 'ratio-1'))
                for k in ('A_mixed', 'A_same', 'anti_over_relative',
                          'mean_residual', 'parity'):
                    if k in a:
                        r[k] = a[k]
                # THE DEPTH THIS ROW IS VALID FROM, not just the depth it
                # reaches.  Every number here is a rank-1 (rank-2 in mixed)
                # asymptotic, so it is a statement about depths ABOVE the
                # handover, and below it the measured argmax is a different
                # label -- all-ones or near it at T <= 2..25, measured at
                # n = 4..9 in `working_notes.md`.  Quoting an
                # amplitude without the depth it becomes valid at is the error
                # PATTERN.md 2.5 calls "an unquantified large depth".
                h = handover_depth(n, q)
                r['handover_depth_1pct'] = h
                r['argmax_valid_from_T'] = h
                r['argmax_valid_to_T'] = ('no upper limit -- this is a closed '
                                          'form, not a padded curve; the '
                                          'measured curve argmax agrees from '
                                          'the handover depth to the roundoff '
                                          'floor at n <= 10')
                if ('additive' in notion or 'measurable' in notion) \
                        and a['sector'] == 'same' and n <= 32:
                    # 2.3b, one-wall, and it is a real C/A rather than a proxy
                    # -- see `wall_form.c_over_a_one_wall` for why the step's
                    # "Pending" obstruction does not bind on this family.
                    # Capped at n=32 here only for runtime; `wall_form`'s own
                    # stage carries it to n=64.
                    r['C_over_A_one_wall'] = WF.c_over_a_one_wall(n, q, 0)[0]
                elif 'additive' in notion or 'measurable' in notion:
                    r['C_over_A_one_wall'] = None
                r['rank1_residual_at_T_reach'] = (
                    WF.rank1_residual_one_wall(
                        n, q, float(np.log(a['A']/1e-3)/rate))
                    if a['sector'] == 'same' else None)
                for eps in EPS_TARGETS:
                    r[f'T_reach_{eps}'] = float(np.log(a['A']/eps)/rate)
                out.append(r)
    return out


def stage_scaling(recs, verbose=True):
    """ How `T_reach(1e-3)` grows with `n`, per notion -- the local log-log
    slope over successive `n`, which is what the deliverable is FOR.

    Reported as a local exponent rather than a fitted power, because the weak
    notions are `n ln n` and no single exponent describes them: the local slope
    drifts down towards `1` and saying so is the honest statement.
    """
    out = []
    for q in sorted({r['q'] for r in recs}):
        for notion in sorted({r['notion'] for r in recs}):
            sel = [r for r in recs if r['q'] == q and r['notion'] == notion
                   and r.get('value') is not None]
            sel.sort(key=lambda r: r['n'])
            for a, b in zip(sel, sel[1:]):
                out.append(dict(
                    notion=notion, q=q, n_lo=a['n'], n_hi=b['n'],
                    T_lo=a['T_reach_0.001'], T_hi=b['T_reach_0.001'],
                    local_exponent=float(
                        np.log(b['T_reach_0.001']/a['T_reach_0.001'])
                        / np.log(b['n']/a['n']))))
            if verbose and sel:
                tail = [f"{r['n']}:{r['T_reach_0.001']:.0f}" for r in sel[-4:]]
                ex = [o['local_exponent'] for o in out
                      if o['notion'] == notion and o['q'] == q][-3:]
                print(f'  q={q} {notion:22s} T(1e-3) ' + ' '.join(tail)
                      + '   local exponent ' + ' '.join(f'{e:.2f}' for e in ex))
    return out


def run(verbose=True):
    t0 = time.time()
    recs = rows()
    here = os.path.dirname(os.path.abspath(__file__))
    res = os.path.join(here, 'results')
    os.makedirs(res, exist_ok=True)
    written = []
    for notion in sorted({r['notion'] for r in recs}):
        sel = [r for r in recs if r['notion'] == notion]
        sector = next((r['sector'] for r in sel if r.get('sector')), 'same')
        # `__formula`, NOT the bare `<family>__<notion>__<sector>` of
        # CONVENTIONS 7: `path__relative_weak__same.json` already exists and
        # holds phase1's EXACT curve.  Two different objects -- a measured
        # curve and a closed-form depth law -- must not share a filename; the
        # first run of this file overwrote that curve and it had to be
        # restored from git.
        path = os.path.join(res, f'path__{notion}__{sector}__formula.json')
        with open(path, 'w') as fh:
            json.dump(sel, fh, indent=1, sort_keys=True)
        written.append(os.path.basename(path))
    if verbose:
        print('scaling of T_reach(1e-3):')
    sc = stage_scaling(recs, verbose=verbose)
    rec = dict(family='graphs/path', generated_by='families/graphs/path/'
                                                  'deliverables.py',
               code_version=1, notion='all seven non-spectral_gap cells',
               interpreter=sys.executable, status='[D]', tolerance=1e-6,
               route='closed-form amplitudes (wall_form, mixed_form) x exact '
                     'lambda_1 (spectrum)',
               unit='eps_a = 2 max_b TVD for the additive/measurable cells; '
                    'multiplicative for the others',
               files=written, scaling=sc, rows=recs,
               cost_seconds=round(time.time() - t0, 3))
    path = os.path.join(res, 'deliverables.json')
    with open(path, 'w') as fh:
        json.dump(rec, fh, indent=1, sort_keys=True)
    if verbose:
        print(f'wrote {path} and {len(written)} per-notion files  '
              f'({rec["cost_seconds"]} s)')
    return rec


if __name__ == '__main__':
    run()
