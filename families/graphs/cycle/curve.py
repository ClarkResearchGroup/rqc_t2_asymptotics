#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 1.1 and 2.1 for `graphs/cycle`: the exact same-sign depth
curve, the argmax table, and floor-and-plateau.

THE GAUGE IS ADDITIVE, AND THAT IS A CHOICE WITH A REASON.  `PATTERN.md`
section 0.6 item 6 offers two: `w = R_b - pi` propagated by `w K` (needs only
`pi K = pi`) and `u = R_b/pi - 1` propagated by `K u` (needs reversibility
`A6`).  `A6` holds here, so both are available -- but the ratio recursion is the
TRANSPOSE of `shared.kernels.apply_layer`'s direction, and section 0.6 item 1
says a transposed applier is invisible to every diagonal readout.  This family's
own Phase 0b measured that blindness at EXACTLY `0.0e+00` on the diagonal
(`working_notes.md`), so there is no tolerance anywhere that would catch getting
it backwards.  The additive gauge uses the applier in the direction it is
written for and converts to the ratio at readout, where `pi` is a closed form
with exact zeros.  One approximation-free choice, taken to avoid the one error
this family has proved it cannot detect.

The reprojection is `w -= w.sum() * pi`, every step.  It is an exact no-op in
exact arithmetic and is not one in floating point: `pi` is known only to
`eps_mach`, so each step injects a component along the stationary direction and
that component is multiplied by `lambda = 1` forever.  Deleting it as a
micro-optimisation produces a curve that flattens to a CLEAN CONSTANT and passes
a plateau test (section 0.6 item 6), which is why `stage_curve` records the
projection residual per depth rather than trusting the guard silently.

PARITY IS SPLIT BEFORE ANYTHING ELSE (section 0.2).  The same-sign kernel is
reducible into the two parity blocks of `|a|`, each with its own `pi`, and the
Haar reference of a row is its OWN block's stationary measure (`A7`).  Blocks are
run separately and `eps_r = max(eps_even, eps_odd)`.  Leakage out of a block is
asserted, not assumed.

SUPPORT (section 0.6 item 2).  `shared.kernels.stationary` is a closed form, so
its zeros off the block are exact and a ratio is only ever formed on the block's
own index set.  No `> 0` mask is used anywhere; the mask is the block.

WHAT THIS IS FOR.  `spectrum.py` retires the eigensolver on this family -- every
eigenvalue is closed form.  What no spectrum gives is the AMPLITUDE, and
section 0.3 is explicit that the `O(log n)` truth lives in the amplitude and not
in the gap.  This file is the exact curve the amplitude has to be checked
against.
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
from shared import notions as Nn                                   # noqa: E402
from shared import budget as cap                                   # noqa: E402
from families.graphs.cycle import ensemble                         # noqa: E402
from families.graphs.cycle import spectrum                         # noqa: E402


EPS_TARGETS = (1e-1, 1e-2, 1e-3)


def block_index(n, parity):
    return np.where((np.bitwise_count(np.arange(1 << n, dtype=np.int64)) & 1)
                    == parity)[0]


def block_curve(n, q, parity, max_depth, stop_below=None,
                verbose=False):
    """ Exact same-sign depth curve for one parity block, all labels kept.

    Returns one record per depth.  `rel_pair` is the max over ORDERED pairs
    `(b, a)` inside the block of `|R_b(a)/pi(a) - 1|`; `rel_diag` is the same
    restricted to `a = b`.  Both are kept because the diagonal collapse is a
    LICENCE, not a fact (section 0.2), and the two together say whether it holds
    here rather than assuming it.
    """
    idx = block_index(n, parity)
    m = len(idx)
    pi_full = K.stationary(n, q, 'same', parity)
    pi = pi_full[idx]
    assert abs(pi.sum() - 1.0) < 1e-12
    assert np.all(pi > 0.0)

    # w_0(b, .) = delta_b - pi, one column per b in the block.
    S = np.zeros((2,)*n + (m,))
    flat = S.reshape(1 << n, m)
    flat[:, :] = -pi_full[:, None]
    flat[idx, np.arange(m)] += 1.0

    gatesets = ensemble.layers(n)
    floor = Nn.row_functional_floor(n)
    out = []
    for T in range(1, max_depth + 1):
        S = K.apply_layer(S, gatesets, q, 'same')
        flat = S.reshape(1 << n, m)

        leak = float(np.abs(np.delete(flat, idx, axis=0)).max())
        w = flat[idx, :]                                   # (a, b)
        mass = w.sum(axis=0)
        proj = float(np.abs(mass).max())
        w -= mass[None, :]*pi[:, None]                     # reproject, in place

        u = w/pi[:, None]
        au = np.abs(u)
        rel_pair = float(au.max())
        diag = np.abs(u[np.arange(m), np.arange(m)])
        rel_diag = float(diag.max())
        tvd = np.maximum(w, 0.0).sum(axis=0)               # positive part
        tvd_max = float(tvd.max())

        above = rel_diag > 64*floor
        arg = int(idx[int(np.argmax(diag))]) if above else -1
        ties = int((diag >= diag.max()*(1 - 1e-9)).sum()) if above else -1
        arg_t = int(idx[int(np.argmax(tvd))]) if above else -1
        ties_t = int((tvd >= tvd.max()*(1 - 1e-9)).sum()) if above else -1

        out.append(dict(T=T, n=n, q=q, parity=parity, rel_pair=rel_pair,
                        rel_diag=rel_diag, tvd_max=tvd_max, leak=leak,
                        proj_residual=proj, floor=floor,
                        argmax_rel=arg, ties_rel=ties,
                        argmax_tvd=arg_t, ties_tvd=ties_t))
        if verbose and T % 20 == 0:
            print(f'    n={n} p={parity} T={T:>3} rel_pair {rel_pair:.3e} '
                  f'rel_diag {rel_diag:.3e} leak {leak:.1e}')
        if stop_below is not None and rel_pair < stop_below:
            break
    return out


def depth_to_reach(rows, key, target):
    """ Smallest real `T` with `curve(T) <= target`, log-linearly interpolated.
    `None` if the curve never gets there inside the scan. """
    prev = None
    for r in rows:
        v = r[key]
        if v <= target:
            if prev is None:
                return float(r['T'])
            t0, v0 = prev
            if v0 <= v:
                return float(r['T'])
            f = (np.log(v0) - np.log(target))/(np.log(v0) - np.log(v))
            return float(t0 + f*(r['T'] - t0))
        prev = (r['T'], v)
    return None


def plateau(rows, key, lam1, lo=1e-3, hi=1e-1):
    """ Floor-and-plateau (section 0.6 item 6), plateau treated as primary.

    Over the window where the curve runs between `lo` and `hi`, report the
    spread of `curve(T)/lam1^T`.  A clean geometric decay makes this flat.
    A TOO-clean plateau below the floor is the symptom the section warns about,
    so the floor is reported beside it rather than instead of it.
    """
    r = [x for x in rows if lo <= x[key] <= hi]
    if len(r) < 3:
        return dict(window=len(r), spread=None, ratio_first=None,
                    ratio_last=None)
    a = np.array([x[key]/lam1**x['T'] for x in r])
    return dict(window=len(r), spread=float(a.max()/a.min()),
                ratio_first=float(a[0]), ratio_last=float(a[-1]),
                T_lo=int(r[0]['T']), T_hi=int(r[-1]['T']))


def stage_curve(ns, q=2, max_depth=400, verbose=True):
    rows, summary = [], []
    for n in ns:
        t0 = time.time()
        # Block 0 is the dominant one at every n (`spectrum.py`), so it is the
        # one that sets the depth range; block 1 is then run to exactly that
        # depth rather than to its own stopping rule.  Running each to its own
        # rule truncates the COMBINED curve at the faster block's length, which
        # silently cut the n=4 scan off above 1e-3 the first time this ran.
        per = {0: block_curve(n, q, 0, max_depth, stop_below=1e-4,
                              verbose=verbose)}
        L = len(per[0])
        per[1] = block_curve(n, q, 1, L, stop_below=None, verbose=verbose)
        assert per[0][-1]['rel_pair'] >= per[1][-1]['rel_pair'], (
            'block 1 outlives block 0; the dominant-block assumption in '
            'spectrum.py is wrong at this n')
        rows.extend(per[0]); rows.extend(per[1])
        lam1 = spectrum.lambda_1(n, q)

        # eps_r = max over the two parity classes, depth by depth.
        T_max = min(len(per[0]), len(per[1]))
        comb = [dict(T=t + 1,
                     rel_pair=max(per[0][t]['rel_pair'], per[1][t]['rel_pair']),
                     rel_diag=max(per[0][t]['rel_diag'], per[1][t]['rel_diag']),
                     tvd_max=max(per[0][t]['tvd_max'], per[1][t]['tvd_max']))
                for t in range(T_max)]
        s = dict(n=n, q=q, lambda_1=lam1, seconds=round(time.time() - t0, 2),
                 depths=T_max,
                 max_leak=max(r['leak'] for r in per[0] + per[1]),
                 max_proj_residual=max(r['proj_residual']
                                       for r in per[0] + per[1]),
                 collapse_ratio=max(c['rel_pair']/c['rel_diag']
                                    for c in comb if c['rel_diag'] > 0),
                 plateau_rel=plateau(comb, 'rel_pair', lam1),
                 plateau_tvd=plateau(comb, 'tvd_max', lam1))
        for e in EPS_TARGETS:
            s[f'T_rel_{e:g}'] = depth_to_reach(comb, 'rel_pair', e)
            s[f'T_tvd_{e:g}'] = depth_to_reach(comb, 'tvd_max', e)
        summary.append(s)
        if verbose:
            print(f'  n={n:>2} lam1={lam1:.6f} depths={T_max} '
                  f'T(1e-1,1e-2,1e-3)='
                  + ','.join('--' if s[f'T_rel_{e:g}'] is None
                             else f'{s[f"T_rel_{e:g}"]:.1f}'
                             for e in EPS_TARGETS) + '  '
                  f'plateau spread {s["plateau_rel"]["spread"]:.4f}  '
                  f'pair/diag {s["collapse_ratio"]:.4f}  '
                  f'leak {s["max_leak"]:.1e}  [{s["seconds"]}s]')
    return rows, summary


def slopes(summary, key):
    """ `PATTERN.md` 1.2: `dT/d ln n`, fitted over the largest half-decade. """
    ns = np.array([s['n'] for s in summary], float)
    keep = ns >= ns.max()/np.sqrt(10.0)
    out = {}
    for e in EPS_TARGETS:
        y = np.array([s[f'{key}_{e:g}'] for s in summary], float)
        good = keep & np.isfinite(y)
        if good.sum() >= 2:
            out[f'{e:g}'] = float(np.polyfit(np.log(ns[good]),
                                             y[good], 1)[0])
    return out


def run(ns=tuple(range(4, 11)), q=2, verbose=True):
    cap.hard_cap()
    #: MEASURED: n=10 both blocks is ~2 s of layer applications for a few
    #: hundred depths; the cost is `n * 4^n` per layer and quadruples per site.
    token = cap.predict('graphs/cycle Phase 1 exact curve', 120.0, ns=list(ns))
    t0 = time.time()
    rows, summary = stage_curve(ns, q, verbose=verbose)
    budget = cap.check(token)
    cap.clear_cap()
    sl = dict(relative=slopes(summary, 'T_rel'), additive=slopes(summary,
                                                                'T_tvd'))
    if verbose:
        print('== 1.2: dT/d ln n over the largest half-decade of n ==')
        for k, v in sl.items():
            print(f'  {k}: ' + ', '.join(f'eps={a}: {b:.3f}'
                                         for a, b in v.items()))
    ok = (all(s['max_leak'] < 1e-12 for s in summary)
          and all(s['plateau_rel']['spread'] is not None
                  and s['plateau_rel']['spread'] < 1.5 for s in summary))
    return dict(family='graphs/cycle', sector='same',
                generated_by='families/graphs/cycle/curve.py',
                code_version=1, interpreter=sys.executable,
                cost_seconds=round(time.time() - t0, 3), budget=budget,
                summary=summary, slopes=sl, rows=rows, passed=bool(ok))


if __name__ == '__main__':
    ns = tuple(int(x) for x in sys.argv[1:]) or tuple(range(4, 11))
    res = run(ns)
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference')
    os.makedirs(d, exist_ok=True)
    tag = f'{min(ns)}_{max(ns)}'
    p = os.path.join(d, f'curve_same_n{tag}.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\ncurve {"PASSED" if res["passed"] else "FAILED"} in '
          f'{res["cost_seconds"]:.1f}s -> {p}')
    sys.exit(0 if res['passed'] else 1)
