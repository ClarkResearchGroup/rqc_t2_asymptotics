#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
THE MANUAL CHECK on `notions_sweep.py` -- exact curve against the asymptotic
form, drawn so it can be looked at rather than trusted.

Per the user: a plateau detector is optional, eyeballing the exact data against
the asymptotic approximation is not.  This file exists so the automated
extraction is never the only thing that has seen the curve.

WHAT TO LOOK FOR, in the order it usually goes wrong:

1. **Does the dashed line lie on the solid one in the TAIL?**  That is the
   whole claim: `eps(T) -> A lam^T`.  If the dashed line is parallel but
   offset, the amplitude is wrong.  If it is not parallel, the RATE is wrong
   and the amplitude is meaningless -- do not read a number off that panel.
2. **Does the fit window (shaded) sit after the elbow and above the floor?**  A
   window touching the left edge is a pre-elbow plateau: `graphs/path` n=10
   `additive_strong` chose exactly that, at `lam = 0.99936` against a true tail
   `lam = 0.97335`.
3. **Does the curve reach the floor (dotted) inside the window?**  Below it the
   local rate turns back UP and the plateau is noise wearing a trend.
4. **Do the notions run parallel to each other?**  Expected, not proved -- see
   `lambda_consistency` in the sweep output.  Where they are NOT parallel, that
   is a finding to chase, not a defect to tune away.

Run:  python families/graphs/notions_sweep_check.py [--fam complete] [--png OUT]
"""

import argparse
import glob
import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))

NOTIONS = ('anticoncentration', 'relative_weak',
           'additive_weak', 'additive_strong')
COLOUR = {'anticoncentration': '#1f77b4', 'relative_weak': '#2ca02c',
          'additive_weak': '#d62728', 'additive_strong': '#9467bd'}

#: Published asymptotic `-ln(lam) * n / g` from `theory/all_families.tex`, for
#: the reference line. These are LARGE-n values; the finite-n data is not
#: expected to sit on them, and the panel title reports both so the gap is
#: visible rather than argued about.
PUBLISHED = {'complete': 1.200, 'cycle': 0.400, 'path': 0.200, 'star': 0.750}


def load(fam):
    path = os.path.join(_HERE, f'notions_sweep_{fam}.json')
    if not os.path.exists(path):
        raise SystemExit(f'no sweep output for {fam!r} at {path}')
    return json.load(open(path))


def report(fam, d):
    """ The numbers, printed. The figure is the other half of this. """
    rec = d['families'][fam]
    print('=' * 78)
    print(f"{fam}   published large-n rate*n/g = {PUBLISHED.get(fam, '?')}")
    for n, r in rec['n'].items():
        a = r['analysis']
        anti = a.get('anticoncentration', {})
        eg = anti.get('eigenvalue_gate', {})
        print(f"\n  n={n}  T<={r['tmax']}  {r['cost_seconds']}s"
              f"   eigenvalue gate: "
              f"{'PASS' if eg.get('pass') else 'FAIL'}"
              f" (rel {eg.get('relative_disagreement', float('nan')):.1e})")
        print(f"    {'notion':20s} {'A':>10} {'lam':>11} {'rate*n/g':>9}"
              f" {'window':>13} {'dlam':>8}")
        for k in NOTIONS:
            v = a.get(k, {})
            if 'amplitude' not in v:
                print(f"    {k:20s} {'--':>10}  {v.get('status', 'absent')}")
                continue
            lc = v.get('lambda_consistency', {})
            print(f"    {k:20s} {v['amplitude']:10.4g}"
                  f" {v['lambda_per_layer']:11.7f}"
                  f" {v['minus_ln_lambda_times_n_over_g']:9.4f}"
                  f" {str(v['plateau_depths']):>13}"
                  f" {lc.get('relative_disagreement', float('nan')):8.1e}")


def figure(fam, d, png):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    rec = d['families'][fam]
    ns = list(rec['n'])
    fig, axes = plt.subplots(1, len(ns), figsize=(4.1 * len(ns), 4.3),
                             squeeze=False)
    for ax, n in zip(axes[0], ns):
        r = rec['n'][n]
        a = r['analysis']
        depths = np.array([c['depth'] for c in r['curve']], float)
        floor = None
        for k in NOTIONS:
            v = a.get(k, {})
            vals = np.array([c[k] for c in r['curve']], float)
            m = vals > 0
            ax.semilogy(depths[m], vals[m], '-', lw=1.4, color=COLOUR[k],
                        label=k.replace('_', ' '))
            if 'amplitude' in v:
                floor = v['floor']
                lam, A = v['lambda_per_layer'], v['amplitude']
                ax.semilogy(depths, A * lam ** depths, '--', lw=1.0,
                            color=COLOUR[k], alpha=0.75)
                lo, hi = v['plateau_depths']
                ax.axvspan(lo, hi, color=COLOUR[k], alpha=0.045, lw=0)
        if floor:
            ax.axhline(floor, ls=':', color='k', lw=1.0)
            ax.text(depths[0], floor * 1.6, 'float64 floor', fontsize=6.5)
        meas = a.get('anticoncentration', {}).get(
            'minus_ln_lambda_times_n_over_g', float('nan'))
        ax.set_title(f'{fam}  n={n}\n'
                     f'measured rate$\\cdot n/g$={meas:.3f}   '
                     f'published(large $n$)={PUBLISHED.get(fam, "?")}',
                     fontsize=8.5)
        ax.set_xlabel('depth $T$ (layers = gates here)')
        ax.set_ylim(max(floor * 0.2, 1e-18) if floor else 1e-18, 1e3)
        ax.grid(alpha=0.25, lw=0.5)
    axes[0][0].set_ylabel('notion value')
    axes[0][0].legend(fontsize=6.5, loc='lower left')
    fig.suptitle(f'{fam}: exact curves (solid) vs $A\\lambda^T$ (dashed); '
                 f'shaded = window the amplitude was read in', fontsize=9.5)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(png, dpi=145)
    print(f'\nwrote {png}')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--fam', default=None,
                    help='default: every sweep output present')
    ap.add_argument('--png', default=None)
    args = ap.parse_args()
    fams = ([args.fam] if args.fam else
            sorted(os.path.basename(p)[len('notions_sweep_'):-len('.json')]
                   for p in glob.glob(os.path.join(
                       _HERE, 'notions_sweep_*.json'))
                   if 'check' not in p))
    for fam in fams:
        if fam not in PUBLISHED:
            continue
        d = load(fam)
        report(fam, d)
        png = args.png or os.path.join(_HERE, f'notions_sweep_{fam}.png')
        figure(fam, d, png)


if __name__ == '__main__':
    main()
